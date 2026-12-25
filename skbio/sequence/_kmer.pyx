# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True
# cython: initializedcheck=False

import numpy as np

from cpython.mem cimport PyMem_Malloc, PyMem_Realloc, PyMem_Free
from cpython.unicode cimport PyUnicode_DecodeASCII
from libc.stdint cimport uint8_t, uint64_t
from libc.string cimport memcmp, memcpy, memset


# The hash functions below draw on two public-domain sources:
#
# - SplitMix64 by Sebastiano Vigna (2015): `_mix` is its mixing steps, with
#   their shifts and multipliers, and `_hash_words` multiplies by its increment
#   0x9E3779B97F4A7C15 (2**64 / golden ratio).
#   https://prng.di.unimi.it/splitmix64.c (see licenses/splitmix64.txt)
# - FNV by Glenn Fowler, Landon Curt Noll and Phong Vo: only the 64-bit FNV
#   prime 0x100000001B3 is used. The k-mer hash itself is a polynomial rolling
#   hash, not FNV.
#   http://www.isthe.com/chongo/tech/comp/fnv/ (see licenses/fnv.txt)


# One distinct k-mer found in a sequence.
cdef struct Entry:
    Py_ssize_t first  # start of the first window holding this k-mer
    Py_ssize_t count
    uint64_t hashed


cdef inline uint64_t _mix(uint64_t x) noexcept nogil:
    """Spread the bits of a hash (the finalizer of Vigna's SplitMix64)."""
    x ^= x >> 30
    x *= 0xBF58476D1CE4E5B9ULL
    x ^= x >> 27
    x *= 0x94D049BB133111EBULL
    return x ^ (x >> 31)


cdef inline uint64_t _hash_words(const uint8_t *chars, Py_ssize_t k) noexcept nogil:
    """Hash `k` bytes, eight at a time, for windows that are not rolled."""
    cdef:
        uint64_t word, hashed = 0
        Py_ssize_t i = 0

    while i + 8 <= k:
        memcpy(&word, chars + i, 8)
        hashed = (hashed ^ word) * 0x9E3779B97F4A7C15ULL  # SplitMix64 increment
        hashed ^= hashed >> 29
        i += 8
    while i < k:
        hashed = hashed * 0x100000001B3ULL + chars[i]  # FNV prime
        i += 1
    return hashed


cdef Py_ssize_t *_new_table(
    const Entry *entries, Py_ssize_t size, size_t n_slots
) except NULL:
    """Build a hash table of `n_slots` (a power of two) that indexes `entries`.

    A slot holds the position of an entry plus one, or zero if it is empty.

    """
    cdef:
        Py_ssize_t i
        size_t slot, mask = n_slots - 1
        Py_ssize_t *table = <Py_ssize_t *>PyMem_Malloc(n_slots * sizeof(Py_ssize_t))

    if table is NULL:
        raise MemoryError()
    memset(table, 0, n_slots * sizeof(Py_ssize_t))

    for i in range(size):
        slot = _mix(entries[i].hashed) & mask
        while table[slot]:
            slot = (slot + 1) & mask
        table[slot] = i + 1
    return table


def _kmer_frequencies(const uint8_t[::1] seq, Py_ssize_t k, Py_ssize_t step):
    """Count the k-mers of `seq` that start every `step` characters.

    Parameters
    ----------
    seq : contiguous 1-D array of uint8
        ASCII characters. Any of the 128 values may occur.
    k : int
        The k-mer length, with ``1 <= k <= len(seq)``.
    step : int
        Distance between the starts of consecutive k-mers, at least 1.

    Returns
    -------
    dict of {str : int}
        Count of each k-mer, in order of first occurrence.

    Raises
    ------
    UnicodeDecodeError
        If a k-mer holds a byte that is not ASCII.

    Notes
    -----
    A hash table keeps the position and count of each distinct k-mer, so that
    only one string is built per distinct k-mer. K-mers with equal hashes are
    compared byte by byte. With ``step == 1`` the hash is rolled from one window
    to the next instead of being recomputed.

    """
    cdef:
        Py_ssize_t n = seq.shape[0]
        const uint8_t *chars
        uint64_t base = 0x100000001B3ULL  # FNV prime, the multiplier of the hash
        uint64_t hashed = 0, leading = 1
        Py_ssize_t start = 0, i, index
        Py_ssize_t size = 0, capacity = 64
        size_t slot, n_slots = 128
        Py_ssize_t *table = NULL
        Entry *entries = NULL
        Entry *entry
        void *resized
        dict freqs = {}

    if not (1 <= k <= n and step >= 1):
        raise ValueError("Requires 1 <= k <= len(seq) and step >= 1.")
    chars = &seq[0]

    try:
        entries = <Entry *>PyMem_Malloc(capacity * sizeof(Entry))
        if entries is NULL:
            raise MemoryError()
        table = _new_table(entries, 0, n_slots)

        # weight in the hash of the character that leaves the window
        for i in range(k - 1):
            leading *= base

        while start <= n - k:
            if step > 1:
                hashed = _hash_words(chars + start, k)
            elif start:
                hashed = (hashed - chars[start - 1] * leading) * base
                hashed += chars[start + k - 1]
            else:
                hashed = 0
                for i in range(start, start + k):
                    hashed = hashed * base + chars[i]

            slot = _mix(hashed) & (n_slots - 1)
            while True:
                index = table[slot]
                if not index:
                    entry = &entries[size]
                    entry.first = start
                    entry.count = 1
                    entry.hashed = hashed
                    size += 1
                    table[slot] = size
                    break
                entry = &entries[index - 1]
                if entry.hashed == hashed and not memcmp(
                    chars + entry.first, chars + start, k
                ):
                    entry.count += 1
                    break
                slot = (slot + 1) & (n_slots - 1)

            # Grow before the entries are full. There are twice as many slots as
            # entries, so the table is at most half full.
            if size == capacity:
                capacity *= 2
                resized = PyMem_Realloc(entries, capacity * sizeof(Entry))
                if resized is NULL:
                    raise MemoryError()
                entries = <Entry *>resized
                PyMem_Free(table)
                table = NULL
                n_slots *= 2
                table = _new_table(entries, size, n_slots)

            start += step

        PyMem_Free(table)
        table = NULL

        # Entries are in order of first occurrence, and so are the dict keys.
        for i in range(size):
            entry = &entries[i]
            kmer = PyUnicode_DecodeASCII(<char *>chars + entry.first, k, NULL)
            freqs[kmer] = entry.count
        return freqs

    finally:
        PyMem_Free(table)
        PyMem_Free(entries)


def _kmer_codes(const uint8_t[::1] seq, int k, bint canonical):
    """Encode the k-mers of `seq` that consist only of A, C, G, T and U.

    Parameters
    ----------
    seq : contiguous 1-D array of uint8
        ASCII characters.
    k : int
        The k-mer length, from 1 to 32.
    canonical : bool
        Whether to encode each k-mer as the smaller of itself and its reverse
        complement.

    Returns
    -------
    1-D ndarray of uint64
        Codes in sequence order, with two bits per nucleotide (A = 0, C = 1,
        G = 2, T or U = 3) and the first nucleotide most significant.

    """
    cdef:
        Py_ssize_t n = seq.shape[0]
        Py_ssize_t i, size = 0, run = 0
        uint64_t forward = 0, reverse = 0, mask
        int shift
        uint8_t nucleotide
        uint8_t[256] lookup
        uint64_t[::1] out

    if not 1 <= k <= 32:
        raise ValueError("k must be between 1 and 32.")
    mask = 0xFFFFFFFFFFFFFFFFULL >> (64 - 2 * k)
    shift = 2 * (k - 1)

    memset(lookup, 4, 256)  # 4: not a nucleotide
    lookup[c"A"] = 0
    lookup[c"C"] = 1
    lookup[c"G"] = 2
    lookup[c"T"] = 3
    lookup[c"U"] = 3

    codes = np.empty(max(n - k + 1, 0), dtype=np.uint64)
    out = codes

    for i in range(n):
        nucleotide = lookup[seq[i]]
        if nucleotide > 3:
            run = 0
            continue
        # Roll the k-mer and its reverse complement forward by one nucleotide.
        forward = ((forward << 2) | nucleotide) & mask
        reverse = (reverse >> 2) | (<uint64_t>(3 - nucleotide) << shift)
        run += 1
        if run >= k:
            out[size] = reverse if canonical and reverse < forward else forward
            size += 1

    return codes[:size]
