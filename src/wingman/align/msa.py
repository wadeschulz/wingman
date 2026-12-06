# SPDX-License-Identifier: GPL-3.0-or-later
"""Mode A: multiple alignment of proteins with FAMSA (pyfamsa)."""

from __future__ import annotations

from collections.abc import Sequence

import pyfamsa

from wingman.align.translate import AlignParams


def describe(params: AlignParams) -> str:
    return (f"FAMSA {pyfamsa.famsa_info().version} (pyfamsa {pyfamsa.__version__}), "
            f"PFASUM43, guide tree {params.guide_tree}")


def align_proteins(proteins: Sequence[str], params: AlignParams) -> list[str]:
    """Aligned rows, with ``-`` for gaps, in input order.

    The input must be two or more non-empty sequences over the 20 residues and
    ``X``. FAMSA silently drops ``-`` from its input, so it is refused here.
    """
    if len(proteins) < 2:
        raise ValueError("an alignment needs at least two sequences")
    for protein in proteins:
        if not protein or "-" in protein:
            raise ValueError("aligner input must be non-empty and free of '-'")
    aligner = pyfamsa.Aligner(guide_tree=params.guide_tree, threads=1, keep_duplicates=True)
    sequences = [pyfamsa.Sequence(str(index).encode(), protein.encode())
                 for index, protein in enumerate(proteins)]
    result = aligner.align(sequences)
    # Map back by the index that was used as the ID, never by position alone.
    rows = {int(row.id): row.sequence.decode() for row in result}
    if sorted(rows) != list(range(len(proteins))):
        raise RuntimeError("FAMSA did not return every input sequence")
    return [rows[index] for index in range(len(proteins))]
