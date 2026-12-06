# SPDX-License-Identifier: GPL-3.0-or-later
"""Column and pairwise statistics for a codon alignment (SPEC.md section 4, Statistics)."""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass

from Bio.Data import CodonTable

from wingman.align.pairwise import blosum62
from wingman.align.translate import GAP, PLACEHOLDER, RESIDUES, AlignedRow, Cell

MIN_OCCUPANCY = 0.5  # below this a column has no consensus and is unreliable
RELIABILITY_WINDOW = 5  # columns on each side
IDENTITY_WINDOW = 10  # codons, for the pairwise identity bar
LOW_IDENTITY = 30.0  # percent, over aligned columns
# Fraction of a sequence's residues in aligned columns. Low coverage means *neither*
# sequence reaches it: a real ortholog pair that shares one domain still covers most of
# the shorter protein, while unrelated proteins with free end gaps overlap on little of
# either. Measured on the recorded queries (SPEC.md section 4, Statistics).
LOW_COVERAGE = 0.5

IDENTICAL, SYNONYMOUS, NONSYNONYMOUS, GAPPED = "identical", "synonymous", "nonsynonymous", "gap"


@dataclass(frozen=True)
class ColumnStats:
    """Per-column values, each of length C. ``representatives`` are the rows counted."""

    representatives: tuple[str, ...]  # seq_ids: the reference and one row per species
    occupancy: tuple[float, ...]  # non-gap rows / rows
    identity: tuple[float, ...]  # count of the modal residue / rows
    consensus: str  # modal residue per column, or "-"
    conservation: tuple[float, ...]  # (1 - normalised entropy) x occupancy
    reliable: tuple[bool, ...]
    # Per displayed row, relative to the reference row; empty if there is no reference.
    codon_class: tuple[tuple[str, ...], ...]  # identical | synonymous | nonsynonymous | gap
    base_identity: tuple[tuple[int | None, ...], ...]  # matching bases 0-3; None with a gap


@dataclass(frozen=True)
class PairwiseStats:
    length: int  # alignment columns
    aligned: int  # columns with a residue in both rows
    identical: int
    similar: int  # BLOSUM62 > 0, identities included
    gaps: int  # columns with a gap in either row
    gap_openings: int
    score: float
    coverage_a: float  # aligned columns / residues of A
    coverage_b: float
    identity_window: tuple[float, ...]  # identity in a sliding window, per column

    @property
    def identity_pct(self) -> float:
        """Identical columns over the alignment length (the EMBOSS headline figure)."""
        return _pct(self.identical, self.length)

    @property
    def identity_aligned_pct(self) -> float:
        return _pct(self.identical, self.aligned)

    @property
    def similarity_pct(self) -> float:
        return _pct(self.similar, self.length)

    @property
    def low_identity(self) -> bool:
        return self.identity_aligned_pct < LOW_IDENTITY

    @property
    def low_coverage(self) -> bool:
        """Fewer than half the residues of each sequence are in aligned columns."""
        return max(self.coverage_a, self.coverage_b) < LOW_COVERAGE


def _pct(part: int, whole: int) -> float:
    return 100.0 * part / whole if whole else 0.0


def _score(a: str, b: str) -> float:
    return float(blosum62()[a, b])


# ----------------------------------------------------------------- representatives


def representatives(rows: Sequence[AlignedRow]) -> list[int]:
    """Indexes of the rows that column statistics count: the reference, plus one
    row per species (best, then best-reverse, then method count; first on a tie).

    Keeping every co-ortholog would let the species with the most paralogs
    dominate each column.
    """
    chosen: dict[str, int] = {}
    for index, row in enumerate(rows):
        token = row.record.species.token
        if row.is_reference or token not in chosen or (
                not rows[chosen[token]].is_reference
                and _evidence(row) > _evidence(rows[chosen[token]])):
            chosen[token] = index
    return sorted(chosen.values())


def _evidence(row: AlignedRow) -> tuple[bool, bool, int]:
    ortholog = row.record.ortholog
    if ortholog is None:
        return (False, False, 0)
    return (ortholog.best, ortholog.best_reverse, ortholog.method_count)


# --------------------------------------------------------------------------- columns


def column_stats(rows: Sequence[AlignedRow]) -> ColumnStats:
    n_columns = len(rows[0].cells) if rows else 0
    counted = [rows[i] for i in representatives(rows)]
    reference = next((row for row in rows if row.is_reference), None)
    occupancy, identity, conservation, consensus = [], [], [], []
    for column in range(n_columns):
        residues = [row.cells[column].aa_aligner for row in counted]
        present = [r for r in residues if r != GAP]
        counts = Counter(r for r in present if r in RESIDUES)
        occupancy.append(len(present) / len(counted))
        identity.append(max(counts.values()) / len(counted) if counts else 0.0)
        conservation.append(_conservation(present) * occupancy[-1])
        reference_residue = reference.cells[column].aa_aligner if reference else None
        consensus.append(_consensus(counts, occupancy[-1], reference_residue))
    return ColumnStats(
        representatives=tuple(row.seq_id for row in counted),
        occupancy=tuple(occupancy), identity=tuple(identity), consensus="".join(consensus),
        conservation=tuple(conservation),
        reliable=tuple(_reliable(counted, reference, occupancy)),
        codon_class=tuple(tuple(codon_class(reference.cells[c], row.cells[c],
                                            reference.record.analysis.genetic_code,
                                            row.record.analysis.genetic_code)
                                for c in range(n_columns)) for row in rows)
        if reference else (),
        base_identity=tuple(tuple(_base_identity(reference.cells[c], row.cells[c])
                                  for c in range(n_columns)) for row in rows)
        if reference else (),
    )


def _consensus(counts: Counter[str], occupancy: float, reference: str | None) -> str:
    """The modal residue, or ``-`` below the occupancy threshold. ``X`` never wins.

    Ties go to the reference's residue if it is one of them, then to the
    residue with the highest summed BLOSUM62 score against the column, then
    alphabetically.
    """
    if occupancy < MIN_OCCUPANCY or not counts:
        return GAP
    top = max(counts.values())
    tied = sorted(r for r, n in counts.items() if n == top)
    if len(tied) == 1:
        return tied[0]
    if reference in tied:
        return reference
    return max(tied, key=lambda r: (sum(_score(r, other) * n for other, n in counts.items()),
                                    -ord(r)))


def _conservation(present: Sequence[str]) -> float:
    """1 - Shannon entropy of the non-gap residues, normalised by its maximum for
    that many residues (log2 of the smaller of 20 and the count)."""
    n = len(present)
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    entropy = -sum(c / n * math.log2(c / n) for c in Counter(present).values())
    return 1.0 - entropy / math.log2(min(20, n))


def _reliable(counted: Sequence[AlignedRow], reference: AlignedRow | None,
              occupancy: Sequence[float]) -> list[bool]:
    """A column is unreliable if occupancy is below one half, or the mean BLOSUM62
    score of the counted rows against the reference, over a window of
    ``RELIABILITY_WINDOW`` columns each side, is not positive.

    Pairs with a gap are not scored. A window with nothing to score is unreliable.
    Without a reference only the occupancy test applies.
    """
    n_columns = len(occupancy)
    if reference is None:
        return [o >= MIN_OCCUPANCY for o in occupancy]
    others = [row for row in counted if row is not reference]
    totals, pairs = [0.0] * n_columns, [0] * n_columns
    for column in range(n_columns):
        ref = reference.cells[column].aa_aligner
        if ref == GAP:
            continue
        for row in others:
            residue = row.cells[column].aa_aligner
            if residue != GAP:
                totals[column] += _score(ref, residue)
                pairs[column] += 1
    reliable = []
    for column in range(n_columns):
        lo, hi = max(0, column - RELIABILITY_WINDOW), min(n_columns, column + RELIABILITY_WINDOW + 1)
        n = sum(pairs[lo:hi])
        mean = sum(totals[lo:hi]) / n if n else 0.0
        reliable.append(occupancy[column] >= MIN_OCCUPANCY and mean > 0)
    return reliable


def codon_class(reference: Cell, cell: Cell, reference_code: int = 1, code: int = 1) -> str:
    """How a codon relates to the reference codon in the same column.

    Synonymous means the two codons differ but translate to the same residue,
    each under its own genetic code. A codon with an ambiguous base is
    non-synonymous unless it is identical.
    """
    if reference.is_gap or cell.is_gap:
        return GAPPED
    if reference.codon == cell.codon and reference_code == code:
        return IDENTICAL
    ours, theirs = _translate(cell.codon, code), _translate(reference.codon, reference_code)
    if ours is not None and ours == theirs:
        return IDENTICAL if reference.codon == cell.codon else SYNONYMOUS
    return NONSYNONYMOUS


def _translate(codon: str, code: int) -> str | None:
    table = CodonTable.unambiguous_dna_by_id[code]
    return "*" if codon in table.stop_codons else table.forward_table.get(codon)


def _base_identity(reference: Cell, cell: Cell) -> int | None:
    if reference.is_gap or cell.is_gap:
        return None
    return sum(a == b for a, b in zip(reference.codon, cell.codon, strict=True))


# -------------------------------------------------------------------------- pairwise


def pairwise_stats(a: AlignedRow, b: AlignedRow, score: float) -> PairwiseStats:
    """Identity, similarity, gaps and coverage for two aligned rows.

    A column where either residue is a placeholder (``X``, shown as ``*``, ``U``
    or ``X``) is never identical or similar.
    """
    identical_at = []
    aligned = identical = similar = gaps = openings = 0
    previous = (False, False)
    for cell_a, cell_b in zip(a.cells, b.cells, strict=True):
        gap = (cell_a.is_gap, cell_b.is_gap)
        same = False
        if any(gap):
            gaps += 1
            openings += sum(1 for now, before in zip(gap, previous, strict=True)
                            if now and not before)
        else:
            aligned += 1
            x, y = cell_a.aa_aligner, cell_b.aa_aligner
            if PLACEHOLDER not in (x, y):
                same = x == y
                identical += same
                similar += _score(x, y) > 0
        identical_at.append(same)
        previous = gap
    length = len(a.cells)
    return PairwiseStats(
        length=length, aligned=aligned, identical=identical, similar=similar, gaps=gaps,
        gap_openings=openings, score=score,
        coverage_a=aligned / len(a.record.analysis.codons) if a.record.analysis.codons else 0.0,
        coverage_b=aligned / len(b.record.analysis.codons) if b.record.analysis.codons else 0.0,
        identity_window=_sliding(identical_at, IDENTITY_WINDOW),
    )


def _sliding(values: Sequence[bool], width: int) -> tuple[float, ...]:
    """Mean of ``values`` in a window of ``width`` columns centred on each column."""
    half = width // 2
    out = []
    for index in range(len(values)):
        window = values[max(0, index - half):index - half + width]
        out.append(sum(window) / len(window))
    return tuple(out)
