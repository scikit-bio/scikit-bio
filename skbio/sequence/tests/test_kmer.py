# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

import collections
import itertools
from unittest import TestCase, main

import numpy as np

from skbio import DNA, RNA, Protein, Sequence


def reference_kmer_counts(chars, k, canonical):
    """Count k-mer codes in plain Python."""
    digits = {'A': 0, 'C': 1, 'G': 2, 'T': 3, 'U': 3}

    def encode(values):
        code = 0
        for value in values:
            code = code * 4 + value
        return code

    counts = collections.Counter()
    for i in range(len(chars) - k + 1):
        window = chars[i:i + k]
        if not all(char in digits for char in window):
            continue
        values = [digits[char] for char in window]
        code = encode(values)
        if canonical:
            code = min(code, encode([3 - v for v in reversed(values)]))
        counts[code] += 1

    codes = sorted(counts)
    return codes, [counts[code] for code in codes]


class KmerCountsTests(TestCase):
    def _assert_matches_reference(self, seq, ks):
        for k, canonical in itertools.product(ks, (False, True)):
            exp_codes, exp_counts = reference_kmer_counts(str(seq), k,
                                                          canonical)

            codes, counts = seq.kmer_counts(k, canonical=canonical)

            msg = f'{str(seq)!r}, k={k}, canonical={canonical}'
            self.assertEqual(codes.dtype, np.uint64, msg)
            self.assertEqual(counts.dtype, np.int64, msg)
            self.assertEqual(codes.ndim, 1, msg)
            self.assertEqual(codes.tolist(), exp_codes, msg)
            self.assertEqual(counts.tolist(), exp_counts, msg)

    def test_random_sequences_with_degenerates_and_gaps(self):
        rng = np.random.default_rng(2598)
        for constructor, alphabet in ((DNA, 'ACGTACGTACGTRYSWKMBDHVN-.'),
                                      (RNA, 'ACGUACGUACGURYSWKMBDHVN-.')):
            for length in (0, 1, 2, 3, 5, 8, 13, 40, 80):
                chars = ''.join(
                    alphabet[i]
                    for i in rng.integers(0, len(alphabet), length))
                self._assert_matches_reference(
                    constructor(chars), (1, 2, 3, 5, 8, 31, 32))

    def test_long_sequences_and_large_k(self):
        rng = np.random.default_rng(2598)
        for constructor, alphabet in ((DNA, 'ACGT'), (RNA, 'ACGU')):
            chars = ''.join(alphabet[i] for i in rng.integers(0, 4, 500))
            # one degenerate character, so that some windows are skipped
            chars = chars[:200] + 'N' + chars[200:]
            self._assert_matches_reference(constructor(chars),
                                           (1, 4, 31, 32))

    def test_extreme_codes_for_k_32(self):
        seq = DNA('T' * 32)

        codes, counts = seq.kmer_counts(32)
        self.assertEqual(codes.tolist(), [2**64 - 1])
        self.assertEqual(counts.tolist(), [1])

        codes, counts = seq.kmer_counts(32, canonical=True)
        self.assertEqual(codes.tolist(), [0])
        self.assertEqual(counts.tolist(), [1])

    def test_no_kmers(self):
        for seq in (DNA(''), RNA(''), DNA('ACG'), DNA('NNNNNNNN'),
                    DNA('--------')):
            for canonical in (False, True):
                codes, counts = seq.kmer_counts(4, canonical=canonical)
                self.assertEqual(codes.tolist(), [])
                self.assertEqual(counts.tolist(), [])
                self.assertEqual(codes.dtype, np.uint64)
                self.assertEqual(counts.dtype, np.int64)

    def test_sliced_and_lowercase_sequences(self):
        seq = DNA('acgtTGCAaggcttac', lowercase=True)
        for view in (seq, seq[3:11], seq[::2], seq[::-1]):
            self._assert_matches_reference(view, (1, 2, 5))

    def test_ignores_metadata(self):
        seq = DNA('GATTACA', metadata={'id': 'foo'},
                  positional_metadata={'quality': range(7)})
        seq.interval_metadata.add([(0, 4)], metadata={'gene': 'x'})
        self._assert_matches_reference(seq, (1, 3, 7, 8))

    def test_integer_like_k(self):
        seq = DNA('GATTACA')
        for k in (np.int8(3), np.uint8(3), np.int64(3)):
            self.assertEqual(seq.kmer_counts(k)[0].tolist(),
                             seq.kmer_counts(3)[0].tolist())

    def test_invalid_k(self):
        for seq in (DNA(''), DNA('ACGT' * 20)):
            for k in (-1, 0, 33, 10**30):
                with self.assertRaisesRegex(ValueError,
                                            'k must be between 1 and 32.'):
                    seq.kmer_counts(k)
            for k in (2.0, '3', None):
                with self.assertRaises(TypeError):
                    seq.kmer_counts(k)

    def test_only_nucleotide_sequences(self):
        self.assertFalse(hasattr(Sequence, 'kmer_counts'))
        self.assertFalse(hasattr(Protein, 'kmer_counts'))


if __name__ == '__main__':
    main()
