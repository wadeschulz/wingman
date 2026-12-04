# SPDX-License-Identifier: GPL-3.0-or-later
"""Mode B: global pairwise alignment of two proteins with Biopython."""

from __future__ import annotations

from functools import cache

import Bio
from Bio.Align import PairwiseAligner, substitution_matrices

from wingman.align.translate import AlignParams


@cache
def blosum62():
    return substitution_matrices.load("BLOSUM62")


def describe(params: AlignParams) -> str:
    return (f"Biopython {Bio.__version__} PairwiseAligner, global, BLOSUM62, "
            f"gap open {params.open_gap_score}, extend {params.extend_gap_score}, "
            f"end gaps {params.end_gap_score}")


def align_pair(a: str, b: str, params: AlignParams) -> tuple[str, str, float]:
    """The two aligned rows, with ``-`` for gaps, and the alignment score.

    Only the first optimal alignment is taken. The set of co-optimal alignments
    is never counted or iterated: its size can overflow.
    """
    for protein in (a, b):
        if not protein or "-" in protein:
            raise ValueError("aligner input must be non-empty and free of '-'")
    aligner = PairwiseAligner(
        mode="global", substitution_matrix=blosum62(),
        open_gap_score=params.open_gap_score, extend_gap_score=params.extend_gap_score,
        end_gap_score=params.end_gap_score,
    )
    alignment = aligner.align(a, b)[0]
    return str(alignment[0]), str(alignment[1]), float(alignment.score)
