# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage 6: codon-aware alignment of CDS records.

``align()`` is the second library entry point. It is a pure function of the
records, the mode, and the parameters, it never fetches anything, and it is
re-run whenever the row selection, the mode, the pair, or the parameters change.
"""

from __future__ import annotations

import dataclasses
import hashlib
from collections.abc import Sequence

from wingman.align import msa, pairwise
from wingman.align.stats import ColumnStats, PairwiseStats, column_stats, pairwise_stats
from wingman.align.translate import (
    GUIDE_TREES,
    MAX_PAIRWISE_LENGTH,
    AlignedRow,
    AlignParams,
    Cell,
    CodonAlignment,
    aligner_input,
    back_translate,
    checksum,
    drop_empty_columns,
)
from wingman.models import CdsRecord

__all__ = [
    "GUIDE_TREES", "MODES", "AlignParams", "AlignedRow", "Cell", "CodonAlignment", "ColumnStats",
    "PairwiseStats", "align", "alignment_key", "reorder", "usable_records",
]

MODES = ("msa", "pairwise")


def usable_records(
    records: Sequence[CdsRecord],
) -> tuple[list[CdsRecord], list[tuple[str, str]]]:
    """The records that can be aligned, and ``(seq_id, reason)`` for those left out.

    Left out: a record with an excluding QC flag (no complete codon), and a
    transcript whose CDS is identical to another transcript of the same gene.
    """
    usable, excluded = [], []
    for record in records:
        if not record.alignable:
            flags = ",".join(f.name for f in record.flags if f.severity == "exclude")
            excluded.append((record.seq_id, flags))
        elif record.duplicate_of is not None:
            excluded.append((record.seq_id, f"identical_to:{record.duplicate_of}"))
        else:
            usable.append(record)
    return usable, excluded


def alignment_key(records: Sequence[CdsRecord], mode: str, params: AlignParams | None = None,
                  pair: tuple[str, str] | None = None) -> str:
    """A cache key for ``align()``: sorted sequence checksums, mode, pair, parameters.

    Row order does not change the key, except that the first usable row matters
    when there is no query row, because it then becomes the reference.
    """
    usable, _ = usable_records(records)
    first = usable[0].seq_id if usable and not any(r.role == "query" for r in usable) else ""
    parts = [mode, (params or AlignParams()).key(), "|".join(pair or ()), first,
             *sorted(checksum(r) for r in usable)]
    return hashlib.sha256("\n".join(parts).encode()).hexdigest()


def align(
    records: Sequence[CdsRecord],
    mode: str = "msa",
    params: AlignParams | None = None,
    *,
    pair: tuple[str, str] | None = None,
) -> CodonAlignment:
    """Align the proteins of ``records`` and thread the codons back on.

    ``msa`` aligns every usable record together. ``pairwise`` aligns two:
    ``pair`` names them by ``seq_id`` (A then B); without it, the reference and
    the first other record are used. Rows keep the order of ``records``. The
    reference is the query row, or the first row if there is none; in pairwise
    mode it is sequence A.

    With fewer than two usable records no aligner is called and the rows are
    returned ungapped. A subset is always aligned afresh; it is never the full
    alignment with rows removed.
    """
    if mode not in MODES:
        raise ValueError(f"mode must be one of {MODES}, not {mode!r}")
    params = params or AlignParams()
    usable, excluded = usable_records(records)
    warnings: list[str] = []

    if mode == "pairwise":
        usable, reference_id = _pair(usable, pair, excluded, warnings)
        description = pairwise.describe(params)
    else:
        if pair is not None:
            raise ValueError("pair applies to pairwise mode only")
        reference_id = next((r.seq_id for r in usable if r.role == "query"),
                            usable[0].seq_id if usable else None)
        description = msa.describe(params)

    score = None
    if len(usable) < 2:
        aligned = {r.seq_id: aligner_input(r)[0] for r in usable}
    else:
        # Sort before aligning so the result does not depend on the row order.
        ordered = sorted(usable, key=lambda r: r.seq_id)
        proteins = [aligner_input(r)[0] for r in ordered]
        if mode == "pairwise":
            a, b = (aligner_input(r)[0] for r in usable)
            row_a, row_b, score = pairwise.align_pair(a, b, params)
            aligned = {usable[0].seq_id: row_a, usable[1].seq_id: row_b}
        else:
            aligned = dict(zip((r.seq_id for r in ordered),
                               msa.align_proteins(proteins, params), strict=True))

    cells = drop_empty_columns([back_translate(r, aligned[r.seq_id]) for r in usable])
    rows = tuple(AlignedRow(r, r.seq_id == reference_id, c)
                 for r, c in zip(usable, cells, strict=True))
    stats = pairwise_stats(rows[0], rows[1], score) if score is not None else None
    if stats is not None and stats.low_identity:
        warnings.append(
            f"low identity ({stats.identity_aligned_pct:.0f}% over aligned columns): "
            f"the alignment may not reflect homology outside conserved domains")
    if stats is not None and stats.low_coverage:
        warnings.append(
            f"low coverage ({stats.aligned} aligned columns: {100 * stats.coverage_a:.0f}% of "
            f"{rows[0].seq_id}, {100 * stats.coverage_b:.0f}% of {rows[1].seq_id}): "
            f"the sequences may be unrelated")
    return CodonAlignment(
        mode=mode, rows=rows, columns=column_stats(rows), pairwise=stats, params=params,
        aligner=description, excluded=tuple(excluded), warnings=tuple(warnings))


def _pair(usable: list[CdsRecord], pair: tuple[str, str] | None,
          excluded: list[tuple[str, str]], warnings: list[str]) -> tuple[list[CdsRecord], str | None]:
    """The two records for pairwise mode (A first), and the reference's seq_id."""
    by_id = {r.seq_id: r for r in usable}
    if pair is not None:
        missing = [seq_id for seq_id in pair if seq_id not in by_id]
        if missing:
            raise ValueError(f"not among the alignable records: {', '.join(missing)}")
        if pair[0] == pair[1]:
            raise ValueError("a pair needs two different sequences")
        chosen = [by_id[pair[0]], by_id[pair[1]]]
    else:
        first = next((r for r in usable if r.role == "query"), usable[0] if usable else None)
        chosen = [first, *[r for r in usable if r is not first][:1]] if first else []
    kept = []
    for record in chosen:
        if len(record.analysis.codons) > MAX_PAIRWISE_LENGTH:
            excluded.append((record.seq_id, "too_long_for_pairwise"))
            warnings.append(f"{record.seq_id} is longer than {MAX_PAIRWISE_LENGTH} residues "
                            f"and was left out of the pairwise alignment")
        else:
            kept.append(record)
    return kept, kept[0].seq_id if kept else None


def reorder(alignment: CodonAlignment, seq_ids: Sequence[str]) -> CodonAlignment:
    """The same alignment with its rows in the order of ``seq_ids``.

    Only the display order changes: the columns, the reference and the statistics
    are those of ``alignment``. ``seq_ids`` must name every row exactly once.
    """
    position = {row.seq_id: index for index, row in enumerate(alignment.rows)}
    if sorted(seq_ids) != sorted(position):
        raise ValueError("seq_ids must name every row of the alignment exactly once")
    order = [position[seq_id] for seq_id in seq_ids]
    stats = alignment.columns
    columns = dataclasses.replace(
        stats,
        codon_class=tuple(stats.codon_class[i] for i in order) if stats.codon_class else (),
        base_identity=(tuple(stats.base_identity[i] for i in order)
                       if stats.base_identity else ()),
    )
    return dataclasses.replace(alignment, rows=tuple(alignment.rows[i] for i in order),
                               columns=columns)
