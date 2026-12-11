# ----------------------------------------------------------------------------
# Copyright (c) 2013--, scikit-bio development team.
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE.txt, distributed with this software.
# ----------------------------------------------------------------------------

from warnings import warn
from itertools import product

import numpy as np

from skbio.alignment import TabularMSA
from skbio.sequence import DNA, RNA, Protein
from skbio.sequence import GrammaredSequence
from skbio.sequence import SubstitutionMatrix
from skbio.util._decorator import deprecated


def local_pairwise_align_nucleotide(
    seq1,
    seq2,
    gap_open_penalty=5,
    gap_extend_penalty=2,
    match_score=2,
    mismatch_score=-3,
    substitution_matrix=None,
):
    """Locally align exactly two nucleotide seqs with Smith-Waterman.

    Parameters
    ----------
    seq1 : DNA or RNA
        The first unaligned sequence.
    seq2 : DNA or RNA
        The second unaligned sequence.
    gap_open_penalty : int or float, optional
        Penalty for opening a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    gap_extend_penalty : int or float, optional
        Penalty for extending a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    match_score : int or float, optional
        The score to add for a match between a pair of bases (this is added
        to the previous best alignment score, so is typically positive).
    mismatch_score : int or float, optional
        The score to add for a mismatch between a pair of bases (this is
        added to the previous best alignment score, so is typically
        negative).
    substitution_matrix: 2D dict (or similar)
        Lookup for substitution scores (these values are added to the
        previous best alignment score). If provided, this overrides
        ``match_score`` and ``mismatch_score``.

    Returns
    -------
    tuple
        ``TabularMSA`` object containing the aligned sequences, alignment score
        (float), and start/end positions of each input sequence (iterable
        of two-item tuples). Note that start/end positions are indexes into the
        unaligned sequences.

    See Also
    --------
    local_pairwise_align
    local_pairwise_align_protein
    global_pairwise_align
    global_pairwise_align_protein
    global_pairwise_align_nucleotide

    Notes
    -----
    Default ``match_score``, ``mismatch_score``, ``gap_open_penalty`` and
    ``gap_extend_penalty`` parameters are derived from the NCBI BLAST
    Server [1]_.

    References
    ----------
    .. [1] http://blast.ncbi.nlm.nih.gov/Blast.cgi

    """
    for seq in seq1, seq2:
        if not isinstance(seq, (DNA, RNA)):
            raise TypeError(
                "`seq1` and `seq2` must be DNA or RNA, not type %r" % type(seq).__name__
            )

    # use the substitution matrix provided by the user, or compute from
    # match_score and mismatch_score if a substitution matrix was not provided
    if substitution_matrix is None:
        substitution_matrix = SubstitutionMatrix.identity(
            "ACGTU", match_score, mismatch_score
        ).to_dict()

    return local_pairwise_align(
        seq1, seq2, gap_open_penalty, gap_extend_penalty, substitution_matrix
    )


def local_pairwise_align_protein(
    seq1, seq2, gap_open_penalty=11, gap_extend_penalty=1, substitution_matrix=None
):
    """Locally align exactly two protein seqs with Smith-Waterman.

    Parameters
    ----------
    seq1 : Protein
        The first unaligned sequence.
    seq2 : Protein
        The second unaligned sequence.
    gap_open_penalty : int or float, optional
        Penalty for opening a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    gap_extend_penalty : int or float, optional
        Penalty for extending a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    substitution_matrix: 2D dict (or similar), optional
        Lookup for substitution scores (these values are added to the
        previous best alignment score); default is BLOSUM 50.

    Returns
    -------
    tuple
        ``TabularMSA`` object containing the aligned sequences, alignment score
        (float), and start/end positions of each input sequence (iterable
        of two-item tuples). Note that start/end positions are indexes into the
        unaligned sequences.

    See Also
    --------
    local_pairwise_align
    local_pairwise_align_nucleotide
    global_pairwise_align
    global_pairwise_align_protein
    global_pairwise_align_nucleotide

    Notes
    -----
    Default ``gap_open_penalty`` and ``gap_extend_penalty`` parameters are
    derived from the NCBI BLAST Server [1]_.

    The BLOSUM (blocks substitution matrices) amino acid substitution matrices
    were originally defined in [2]_.

    References
    ----------
    .. [1] http://blast.ncbi.nlm.nih.gov/Blast.cgi
    .. [2] Amino acid substitution matrices from protein blocks.
       S Henikoff and J G Henikoff.
       Proc Natl Acad Sci U S A. Nov 15, 1992; 89(22): 10915-10919.

    """
    for seq in seq1, seq2:
        if not isinstance(seq, Protein):
            raise TypeError(
                "`seq1` and `seq2` must be Protein, not type %r" % type(seq).__name__
            )

    if substitution_matrix is None:
        substitution_matrix = SubstitutionMatrix.by_name("BLOSUM50").to_dict()

    return local_pairwise_align(
        seq1, seq2, gap_open_penalty, gap_extend_penalty, substitution_matrix
    )


def local_pairwise_align(
    seq1, seq2, gap_open_penalty, gap_extend_penalty, substitution_matrix
):
    """Locally align exactly two seqs with Smith-Waterman.

    Parameters
    ----------
    seq1 : GrammaredSequence
        The first unaligned sequence.
    seq2 : GrammaredSequence
        The second unaligned sequence.
    gap_open_penalty : int or float
        Penalty for opening a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    gap_extend_penalty : int or float
        Penalty for extending a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    substitution_matrix: 2D dict (or similar)
        Lookup for substitution scores (these values are added to the
        previous best alignment score).

    Returns
    -------
    tuple
        ``TabularMSA`` object containing the aligned sequences, alignment score
        (float), and start/end positions of each input sequence (iterable
        of two-item tuples). Note that start/end positions are indexes into the
        unaligned sequences.

    See Also
    --------
    local_pairwise_align_protein
    local_pairwise_align_nucleotide
    global_pairwise_align
    global_pairwise_align_protein
    global_pairwise_align_nucleotide

    Notes
    -----
    This algorithm was originally described in [1]_. The scikit-bio
    implementation was validated against the EMBOSS water web server [2]_.

    References
    ----------
    .. [1] Identification of common molecular subsequences.
       Smith TF, Waterman MS.
       J Mol Biol. 1981 Mar 25;147(1):195-7.
    .. [2] http://www.ebi.ac.uk/Tools/psa/emboss_water/

    """
    warn(
        "You're using skbio's pure Python implementation of local pairwise "
        "alignment. This is known to be very slow. We recommend using the "
        "efficient `skbio.alignment.pair_align` function instead.",
        PendingDeprecationWarning,
    )

    for seq in seq1, seq2:
        if not isinstance(seq, GrammaredSequence):
            raise TypeError(
                "`seq1` and `seq2` must be %r subclasses, not type %r"
                % (GrammaredSequence.__name__, type(seq).__name__)
            )

    if type(seq1) is not type(seq2):
        raise TypeError(
            "`seq1` and `seq2` must be the same type: %r != %r"
            % (type(seq1).__name__, type(seq2).__name__)
        )

    seq1 = _coerce_alignment_input_type(seq1)
    seq2 = _coerce_alignment_input_type(seq2)

    score_matrix, traceback_matrix, state_traceback = (
        _compute_score_and_traceback_matrices(
            seq1,
            seq2,
            gap_open_penalty,
            gap_extend_penalty,
            substitution_matrix,
            new_alignment_score=0.0,
            init_matrices_f=_init_matrices_sw,
            return_state_matrices=True,
        )
    )

    end_row_position, end_col_position = np.unravel_index(
        np.argmax(score_matrix), score_matrix.shape
    )

    aligned1, aligned2, score, seq1_start_position, seq2_start_position = _traceback(
        traceback_matrix,
        score_matrix,
        seq1,
        seq2,
        end_row_position,
        end_col_position,
        state_traceback=state_traceback,
    )
    start_end_positions = [
        (seq1_start_position, end_col_position - 1),
        (seq2_start_position, end_row_position - 1),
    ]

    msa = TabularMSA(aligned1 + aligned2)

    return msa, score, start_end_positions


def global_pairwise_align_nucleotide(
    seq1,
    seq2,
    gap_open_penalty=5,
    gap_extend_penalty=2,
    match_score=1,
    mismatch_score=-2,
    substitution_matrix=None,
    penalize_terminal_gaps=False,
):
    """Globally align nucleotide seqs or alignments with Needleman-Wunsch.

    Parameters
    ----------
    seq1 : DNA, RNA, or TabularMSA[DNA|RNA]
        The first unaligned sequence(s).
    seq2 : DNA, RNA, or TabularMSA[DNA|RNA]
        The second unaligned sequence(s).
    gap_open_penalty : int or float, optional
        Penalty for opening a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    gap_extend_penalty : int or float, optional
        Penalty for extending a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    match_score : int or float, optional
        The score to add for a match between a pair of bases (this is added
        to the previous best alignment score, so is typically positive).
    mismatch_score : int or float, optional
        The score to add for a mismatch between a pair of bases (this is
        added to the previous best alignment score, so is typically
        negative).
    substitution_matrix: 2D dict (or similar)
        Lookup for substitution scores (these values are added to the
        previous best alignment score). If provided, this overrides
        ``match_score`` and ``mismatch_score``.
    penalize_terminal_gaps: bool, optional
        If True, will continue to penalize gaps even after one sequence has
        been aligned through its end. This behavior is true Needleman-Wunsch
        alignment, but results in (biologically irrelevant) artifacts when
        the sequences being aligned are of different length. This is ``False``
        by default, which is very likely to be the behavior you want in all or
        nearly all cases.

    Returns
    -------
    tuple
        ``TabularMSA`` object containing the aligned sequences, alignment score
        (float), and start/end positions of each input sequence (iterable
        of two-item tuples). Note that start/end positions are indexes into the
        unaligned sequences.

    See Also
    --------
    local_pairwise_align
    local_pairwise_align_protein
    local_pairwise_align_nucleotide
    global_pairwise_align
    global_pairwise_align_protein

    Notes
    -----
    Default ``match_score``, ``mismatch_score``, ``gap_open_penalty`` and
    ``gap_extend_penalty`` parameters are derived from the NCBI BLAST
    Server [1]_.

    This function can be use to align either a pair of sequences, a pair of
    alignments, or a sequence and an alignment.

    References
    ----------
    .. [1] http://blast.ncbi.nlm.nih.gov/Blast.cgi

    """
    for seq in seq1, seq2:
        if not isinstance(seq, (DNA, RNA, TabularMSA)):
            raise TypeError(
                "`seq1` and `seq2` must be DNA, RNA, or TabularMSA, not type "
                "%r" % type(seq).__name__
            )
        if isinstance(seq, TabularMSA) and not issubclass(seq.dtype, (DNA, RNA)):
            raise TypeError(
                "`seq1` and `seq2` must be TabularMSA with DNA or RNA dtype, "
                "not dtype %r" % seq.dtype.__name__
            )

    # use the substitution matrix provided by the user, or compute from
    # match_score and mismatch_score if a substitution matrix was not provided
    if substitution_matrix is None:
        substitution_matrix = SubstitutionMatrix.identity(
            "ACGTU", match_score, mismatch_score
        ).to_dict()

    return global_pairwise_align(
        seq1,
        seq2,
        gap_open_penalty,
        gap_extend_penalty,
        substitution_matrix,
        penalize_terminal_gaps=penalize_terminal_gaps,
    )


def global_pairwise_align_protein(
    seq1,
    seq2,
    gap_open_penalty=11,
    gap_extend_penalty=1,
    substitution_matrix=None,
    penalize_terminal_gaps=False,
):
    """Globally align pair of protein seqs or alignments with Needleman-Wunsch.

    Parameters
    ----------
    seq1 : Protein or TabularMSA[Protein]
        The first unaligned sequence(s).
    seq2 : Protein or TabularMSA[Protein]
        The second unaligned sequence(s).
    gap_open_penalty : int or float, optional
        Penalty for opening a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    gap_extend_penalty : int or float, optional
        Penalty for extending a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    substitution_matrix: 2D dict (or similar), optional
        Lookup for substitution scores (these values are added to the
        previous best alignment score); default is BLOSUM 50.
    penalize_terminal_gaps: bool, optional
        If True, will continue to penalize gaps even after one sequence has
        been aligned through its end. This behavior is true Needleman-Wunsch
        alignment, but results in (biologically irrelevant) artifacts when
        the sequences being aligned are of different length. This is ``False``
        by default, which is very likely to be the behavior you want in all or
        nearly all cases.

    Returns
    -------
    tuple
        ``TabularMSA`` object containing the aligned sequences, alignment score
        (float), and start/end positions of each input sequence (iterable
        of two-item tuples). Note that start/end positions are indexes into the
        unaligned sequences.

    See Also
    --------
    local_pairwise_align
    local_pairwise_align_protein
    local_pairwise_align_nucleotide
    global_pairwise_align
    global_pairwise_align_nucleotide

    Notes
    -----
    Default ``gap_open_penalty`` and ``gap_extend_penalty`` parameters are
    derived from the NCBI BLAST Server [1]_.

    The BLOSUM (blocks substitution matrices) amino acid substitution matrices
    were originally defined in [2]_.

    This function can be use to align either a pair of sequences, a pair of
    alignments, or a sequence and an alignment.

    References
    ----------
    .. [1] http://blast.ncbi.nlm.nih.gov/Blast.cgi
    .. [2] Amino acid substitution matrices from protein blocks.
       S Henikoff and J G Henikoff.
       Proc Natl Acad Sci U S A. Nov 15, 1992; 89(22): 10915-10919.

    """
    for seq in seq1, seq2:
        if not isinstance(seq, (Protein, TabularMSA)):
            raise TypeError(
                "`seq1` and `seq2` must be Protein or TabularMSA, not type %r"
                % type(seq).__name__
            )
        if isinstance(seq, TabularMSA) and not issubclass(seq.dtype, Protein):
            raise TypeError(
                "`seq1` and `seq2` must be TabularMSA with Protein dtype, "
                "not dtype %r" % seq.dtype.__name__
            )

    if substitution_matrix is None:
        substitution_matrix = SubstitutionMatrix.by_name("BLOSUM50").to_dict()

    return global_pairwise_align(
        seq1,
        seq2,
        gap_open_penalty,
        gap_extend_penalty,
        substitution_matrix,
        penalize_terminal_gaps=penalize_terminal_gaps,
    )


def global_pairwise_align(
    seq1,
    seq2,
    gap_open_penalty,
    gap_extend_penalty,
    substitution_matrix,
    penalize_terminal_gaps=False,
):
    """Globally align a pair of seqs or alignments with Needleman-Wunsch.

    Parameters
    ----------
    seq1 : GrammaredSequence or TabularMSA
        The first unaligned sequence(s).
    seq2 : GrammaredSequence or TabularMSA
        The second unaligned sequence(s).
    gap_open_penalty : int or float
        Penalty for opening a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    gap_extend_penalty : int or float
        Penalty for extending a gap (this is subtracted from previous best
        alignment score, so is typically positive).
    substitution_matrix: 2D dict (or similar)
        Lookup for substitution scores (these values are added to the
        previous best alignment score).
    penalize_terminal_gaps: bool, optional
        If True, will continue to penalize gaps even after one sequence has
        been aligned through its end. This behavior is true Needleman-Wunsch
        alignment, but results in (biologically irrelevant) artifacts when
        the sequences being aligned are of different length. This is ``False``
        by default, which is very likely to be the behavior you want in all or
        nearly all cases.

    Returns
    -------
    tuple
        ``TabularMSA`` object containing the aligned sequences, alignment score
        (float), and start/end positions of each input sequence (iterable
        of two-item tuples). Note that start/end positions are indexes into the
        unaligned sequences.

    See Also
    --------
    local_pairwise_align
    local_pairwise_align_protein
    local_pairwise_align_nucleotide
    global_pairwise_align_protein
    global_pairwise_align_nucleotide

    Notes
    -----
    This algorithm (in a slightly more basic form) was originally described
    in [1]_. The scikit-bio implementation was validated against the
    EMBOSS needle web server [2]_.

    This function can be use to align either a pair of sequences, a pair of
    alignments, or a sequence and an alignment.

    References
    ----------
    .. [1] A general method applicable to the search for similarities in
       the amino acid sequence of two proteins.
       Needleman SB, Wunsch CD.
       J Mol Biol. 1970 Mar;48(3):443-53.
    .. [2] http://www.ebi.ac.uk/Tools/psa/emboss_needle/

    """
    warn(
        "You're using skbio's pure Python implementation of global pairwise "
        "alignment. This is known to be very slow. We recommend using the "
        "efficient `skbio.alignment.pair_align` function instead.",
        PendingDeprecationWarning,
    )

    for seq in seq1, seq2:
        # We don't need to check the case where `seq` is a `TabularMSA` with a
        # dtype that isn't a subclass of `GrammaredSequence`, this is
        # guaranteed by `TabularMSA`.
        if not isinstance(seq, (GrammaredSequence, TabularMSA)):
            raise TypeError(
                "`seq1` and `seq2` must be GrammaredSequence subclasses or "
                "TabularMSA, not type %r" % type(seq).__name__
            )

    seq1 = _coerce_alignment_input_type(seq1)
    seq2 = _coerce_alignment_input_type(seq2)

    if seq1.dtype is not seq2.dtype:
        raise TypeError(
            "`seq1` and `seq2` must have the same dtype: %r != %r"
            % (seq1.dtype.__name__, seq2.dtype.__name__)
        )

    if penalize_terminal_gaps:
        init_matrices_f = _init_matrices_nw
    else:
        init_matrices_f = _init_matrices_nw_no_terminal_gap_penalty

    score_matrix, traceback_matrix, state_traceback = (
        _compute_score_and_traceback_matrices(
            seq1,
            seq2,
            gap_open_penalty,
            gap_extend_penalty,
            substitution_matrix,
            new_alignment_score=-np.inf,
            init_matrices_f=init_matrices_f,
            penalize_terminal_gaps=penalize_terminal_gaps,
            return_state_matrices=True,
        )
    )

    end_row_position = traceback_matrix.shape[0] - 1
    end_col_position = traceback_matrix.shape[1] - 1

    aligned1, aligned2, score, seq1_start_position, seq2_start_position = _traceback(
        traceback_matrix,
        score_matrix,
        seq1,
        seq2,
        end_row_position,
        end_col_position,
        state_traceback=state_traceback,
    )
    start_end_positions = [
        (seq1_start_position, end_col_position - 1),
        (seq2_start_position, end_row_position - 1),
    ]

    msa = TabularMSA(aligned1 + aligned2)

    return msa, score, start_end_positions


# Functions from here allow for generalized (global or local) alignment. I
# will likely want to put these in a single object to make the naming a little
# less clunky.


def _coerce_alignment_input_type(seq):
    if isinstance(seq, GrammaredSequence):
        return TabularMSA([seq])
    else:
        return seq


_traceback_encoding = {
    "match": 1,
    "vertical-gap": 2,
    "horizontal-gap": 3,
    "uninitialized": -1,
    "alignment-end": 0,
}


def _init_matrices_sw(aln1, aln2, gap_open_penalty, gap_extend_penalty):
    shape = (aln2.shape.position + 1, aln1.shape.position + 1)
    score_matrix = np.zeros(shape)
    traceback_matrix = np.zeros(shape, dtype=int)
    traceback_matrix += _traceback_encoding["uninitialized"]
    traceback_matrix[0, :] = _traceback_encoding["alignment-end"]
    traceback_matrix[:, 0] = _traceback_encoding["alignment-end"]
    return score_matrix, traceback_matrix


def _init_matrices_nw(aln1, aln2, gap_open_penalty, gap_extend_penalty):
    shape = (aln2.shape.position + 1, aln1.shape.position + 1)
    score_matrix = np.zeros(shape)
    traceback_matrix = np.zeros(shape, dtype=int)
    traceback_matrix += _traceback_encoding["uninitialized"]
    traceback_matrix[0, 0] = _traceback_encoding["alignment-end"]

    # cache some values for quicker access
    vgap = _traceback_encoding["vertical-gap"]
    hgap = _traceback_encoding["horizontal-gap"]

    for i in range(1, shape[0]):
        score_matrix[i, 0] = -gap_open_penalty - ((i - 1) * gap_extend_penalty)
        traceback_matrix[i, 0] = vgap

    for i in range(1, shape[1]):
        score_matrix[0, i] = -gap_open_penalty - ((i - 1) * gap_extend_penalty)
        traceback_matrix[0, i] = hgap

    return score_matrix, traceback_matrix


def _init_matrices_nw_no_terminal_gap_penalty(
    aln1, aln2, gap_open_penalty, gap_extend_penalty
):
    shape = (aln2.shape.position + 1, aln1.shape.position + 1)
    score_matrix = np.zeros(shape)
    traceback_matrix = np.zeros(shape, dtype=int)
    traceback_matrix += _traceback_encoding["uninitialized"]
    traceback_matrix[0, 0] = _traceback_encoding["alignment-end"]

    # cache some values for quicker access
    vgap = _traceback_encoding["vertical-gap"]
    hgap = _traceback_encoding["horizontal-gap"]

    for i in range(1, shape[0]):
        traceback_matrix[i, 0] = vgap

    for i in range(1, shape[1]):
        traceback_matrix[0, i] = hgap

    return score_matrix, traceback_matrix


def _compute_substitution_score(
    aln1_chars, aln2_chars, substitution_matrix, gap_substitution_score, gap_chars
):
    substitution_score = 0
    for aln1_char, aln2_char in product(aln1_chars, aln2_chars):
        if aln1_char in gap_chars or aln2_char in gap_chars:
            substitution_score += gap_substitution_score
        else:
            try:
                substitution_score += substitution_matrix[aln1_char][aln2_char]
            except KeyError:
                offending_chars = [
                    c for c in (aln1_char, aln2_char) if c not in substitution_matrix
                ]
                raise ValueError(
                    "One of the sequences contains a character that is "
                    "not contained in the substitution matrix. Are you "
                    "using an appropriate substitution matrix for your "
                    "sequence type (e.g., a nucleotide substitution "
                    "matrix does not make sense for aligning protein "
                    "sequences)? Does your sequence contain invalid "
                    "characters? The offending character(s) is: "
                    " %s." % ", ".join(offending_chars)
                )
    substitution_score /= len(aln1_chars) * len(aln2_chars)
    return substitution_score


def _compute_score_and_traceback_matrices(
    aln1,
    aln2,
    gap_open_penalty,
    gap_extend_penalty,
    substitution_matrix,
    new_alignment_score=-np.inf,
    init_matrices_f=_init_matrices_nw,
    penalize_terminal_gaps=True,
    gap_substitution_score=0,
    return_state_matrices=False,
):
    """Return dynamic programming (score) and traceback matrices.

    A note on the ``penalize_terminal_gaps`` parameter. When this value is
    ``False``, this function is no longer true Smith-Waterman/Needleman-Wunsch
    scoring, but when ``True`` it can result in biologically irrelevant
    artifacts in Needleman-Wunsch (global) alignments. Specifically, if one
    sequence is longer than the other (e.g., if aligning a primer sequence to
    an amplification product, or searching for a gene in a genome) the shorter
    sequence will have a long gap inserted. The parameter is ``True`` by
    default (so that this function computes the score and traceback matrices as
    described by the original authors) but the global alignment wrappers pass
    ``False`` by default, so that the global alignment API returns the result
    that users are most likely to be looking for.

    """
    aln1_length = aln1.shape.position
    aln2_length = aln2.shape.position
    # cache some values for quicker/simpler access
    aend = _traceback_encoding["alignment-end"]
    match = _traceback_encoding["match"]
    vgap = _traceback_encoding["vertical-gap"]
    hgap = _traceback_encoding["horizontal-gap"]
    uninit = _traceback_encoding["uninitialized"]

    new_alignment_score = (new_alignment_score, aend)

    # Initialize matrices for the three Gotoh affine-gap states:
    # M (match/mismatch), V (vertical gap in aln1), and H (horizontal gap in aln2)
    score_matrix, traceback_matrix = init_matrices_f(
        aln1, aln2, gap_open_penalty, gap_extend_penalty
    )
    shape = score_matrix.shape
    match_scores = np.full(shape, -np.inf)
    vgap_scores = np.full(shape, -np.inf)
    hgap_scores = np.full(shape, -np.inf)

    match_tback = np.full(shape, uninit, dtype=int)
    vgap_tback = np.full(shape, uninit, dtype=int)
    hgap_tback = np.full(shape, uninit, dtype=int)

    match_scores[0, 0] = 0.0
    match_tback[0, 0] = aend

    if init_matrices_f is _init_matrices_sw:
        match_scores[0, :] = 0.0
        match_scores[:, 0] = 0.0
        match_tback[0, :] = aend
        match_tback[:, 0] = aend
    else:
        for i in range(1, shape[0]):
            vgap_scores[i, 0] = score_matrix[i, 0]
            vgap_tback[i, 0] = match if i == 1 else vgap
        for j in range(1, shape[1]):
            hgap_scores[0, j] = score_matrix[0, j]
            hgap_tback[0, j] = match if j == 1 else hgap

    # Iterate over the characters in aln2 (which corresponds to the vertical
    # sequence in the matrix)
    for aln2_pos, aln2_chars in enumerate(aln2.iter_positions(ignore_metadata=True), 1):
        aln2_chars = str(aln2_chars)

        # Iterate over the characters in aln1 (which corresponds to the
        # horizontal sequence in the matrix)
        for aln1_pos, aln1_chars in enumerate(
            aln1.iter_positions(ignore_metadata=True), 1
        ):
            aln1_chars = str(aln1_chars)

            # compute the score for a match/mismatch
            substitution_score = _compute_substitution_score(
                aln1_chars,
                aln2_chars,
                substitution_matrix,
                gap_substitution_score,
                aln1.dtype.gap_chars,
            )

            match_best = _first_largest(
                [
                    new_alignment_score,
                    (
                        match_scores[aln2_pos - 1, aln1_pos - 1] + substitution_score,
                        match,
                    ),
                    (
                        hgap_scores[aln2_pos - 1, aln1_pos - 1] + substitution_score,
                        hgap,
                    ),
                    (
                        vgap_scores[aln2_pos - 1, aln1_pos - 1] + substitution_score,
                        vgap,
                    ),
                ]
            )
            match_scores[aln2_pos, aln1_pos] = match_best[0]
            match_tback[aln2_pos, aln1_pos] = match_best[1]

            # compute the score for adding a gap in aln2 (vertical)
            if not penalize_terminal_gaps and (aln1_pos == aln1_length):
                # we have reached the end of aln1, so adding vertical gaps
                # (which become gaps in aln1) should no longer
                # be penalized (if penalize_terminal_gaps == False)
                vgap_best = _first_largest(
                    [
                        new_alignment_score,
                        (hgap_scores[aln2_pos - 1, aln1_pos], hgap),
                        (match_scores[aln2_pos - 1, aln1_pos], match),
                        (vgap_scores[aln2_pos - 1, aln1_pos], vgap),
                    ]
                )
            else:
                vgap_best = _first_largest(
                    [
                        new_alignment_score,
                        (
                            hgap_scores[aln2_pos - 1, aln1_pos] - gap_open_penalty,
                            hgap,
                        ),
                        (
                            match_scores[aln2_pos - 1, aln1_pos] - gap_open_penalty,
                            match,
                        ),
                        (
                            vgap_scores[aln2_pos - 1, aln1_pos] - gap_extend_penalty,
                            vgap,
                        ),
                    ]
                )
            vgap_scores[aln2_pos, aln1_pos] = vgap_best[0]
            vgap_tback[aln2_pos, aln1_pos] = vgap_best[1]

            # compute the score for adding a gap in aln1 (horizontal)
            if not penalize_terminal_gaps and (aln2_pos == aln2_length):
                # we have reached the end of aln2, so adding horizontal gaps
                # (which become gaps in aln2) should no longer
                # be penalized (if penalize_terminal_gaps == False)
                hgap_best = _first_largest(
                    [
                        new_alignment_score,
                        (hgap_scores[aln2_pos, aln1_pos - 1], hgap),
                        (match_scores[aln2_pos, aln1_pos - 1], match),
                        (vgap_scores[aln2_pos, aln1_pos - 1], vgap),
                    ]
                )
            else:
                hgap_best = _first_largest(
                    [
                        new_alignment_score,
                        (
                            hgap_scores[aln2_pos, aln1_pos - 1] - gap_extend_penalty,
                            hgap,
                        ),
                        (
                            match_scores[aln2_pos, aln1_pos - 1] - gap_open_penalty,
                            match,
                        ),
                        (
                            vgap_scores[aln2_pos, aln1_pos - 1] - gap_open_penalty,
                            vgap,
                        ),
                    ]
                )
            hgap_scores[aln2_pos, aln1_pos] = hgap_best[0]
            hgap_tback[aln2_pos, aln1_pos] = hgap_best[1]

            # identify the largest score across states to populate the
            # summary score and traceback matrices
            best_score = _first_largest(
                [
                    new_alignment_score,
                    (hgap_scores[aln2_pos, aln1_pos], hgap),
                    (match_scores[aln2_pos, aln1_pos], match),
                    (vgap_scores[aln2_pos, aln1_pos], vgap),
                ]
            )
            score_matrix[aln2_pos, aln1_pos] = best_score[0]
            traceback_matrix[aln2_pos, aln1_pos] = best_score[1]

    if return_state_matrices:
        state_traceback = {
            match: match_tback,
            vgap: vgap_tback,
            hgap: hgap_tback,
        }
        return score_matrix, traceback_matrix, state_traceback

    return score_matrix, traceback_matrix


def _traceback(
    traceback_matrix,
    score_matrix,
    aln1,
    aln2,
    start_row,
    start_col,
    state_traceback=None,
):
    # cache some values for simpler reference
    aend = _traceback_encoding["alignment-end"]
    match = _traceback_encoding["match"]
    vgap = _traceback_encoding["vertical-gap"]
    hgap = _traceback_encoding["horizontal-gap"]
    gap_character = aln1.dtype.default_gap_char

    # initialize the result alignments
    aln1_sequence_count = aln1.shape.sequence
    aligned_seqs1 = [[] for e in range(aln1_sequence_count)]

    aln2_sequence_count = aln2.shape.sequence
    aligned_seqs2 = [[] for e in range(aln2_sequence_count)]

    current_row = start_row
    current_col = start_col

    best_score = score_matrix[current_row, current_col]
    current_value = traceback_matrix[current_row, current_col]

    while current_value != aend:
        if current_value not in (match, vgap, hgap):
            raise ValueError("Invalid value in traceback matrix: %s" % current_value)

        if state_traceback is not None:
            next_value = state_traceback[current_value][current_row, current_col]
            if next_value == aend:
                break
        else:
            next_value = None

        if current_value == match:
            for aligned_seq, input_seq in zip(aligned_seqs1, aln1):
                aligned_seq.append(str(input_seq[current_col - 1]))
            for aligned_seq, input_seq in zip(aligned_seqs2, aln2):
                aligned_seq.append(str(input_seq[current_row - 1]))
            current_row -= 1
            current_col -= 1
        elif current_value == vgap:
            if gap_character is None:
                gap_character = aln1.dtype._check_default_gap_char()
            for aligned_seq in aligned_seqs1:
                aligned_seq.append(gap_character)
            for aligned_seq, input_seq in zip(aligned_seqs2, aln2):
                aligned_seq.append(str(input_seq[current_row - 1]))
            current_row -= 1
        elif current_value == hgap:
            if gap_character is None:
                gap_character = aln1.dtype._check_default_gap_char()
            for aligned_seq, input_seq in zip(aligned_seqs1, aln1):
                aligned_seq.append(str(input_seq[current_col - 1]))
            for aligned_seq in aligned_seqs2:
                aligned_seq.append(gap_character)
            current_col -= 1

        if state_traceback is not None:
            current_value = next_value
        else:
            current_value = traceback_matrix[current_row, current_col]

    for i, (aligned_seq, original) in enumerate(zip(aligned_seqs1, aln1)):
        aligned_seq = "".join(aligned_seq)[::-1]
        constructor = aln1.dtype
        metadata = None
        if original.has_metadata():
            metadata = original.metadata
        aligned_seqs1[i] = constructor(aligned_seq, metadata=metadata, validate=False)

    for i, (aligned_seq, original) in enumerate(zip(aligned_seqs2, aln2)):
        aligned_seq = "".join(aligned_seq)[::-1]
        constructor = aln2.dtype
        metadata = None
        if original.has_metadata():
            metadata = original.metadata
        aligned_seqs2[i] = constructor(aligned_seq, metadata=metadata, validate=False)

    return aligned_seqs1, aligned_seqs2, best_score, current_col, current_row


def _first_largest(scores):
    """Similar to max, but returns the first element achieving the high score.

    If max receives a tuple, it will break a tie for the highest value
    of entry[i] with entry[i+1]. We don't want that here - to better match
    with the results of other tools, we want to be able to define which
    entry is returned in the case of a tie.
    """
    result = scores[0]
    for score, direction in scores[1:]:
        if score > result[0]:
            result = (score, direction)
    return result
