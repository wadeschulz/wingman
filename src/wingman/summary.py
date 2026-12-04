# SPDX-License-Identifier: GPL-3.0-or-later
"""Views of a PipelineResult for a front end: table, selection, notices, QC summary.

Pure functions with no Streamlit in them, so the app stays thin and these can
be tested directly.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence

import pandas as pd

from wingman import __license__, __version__
from wingman.align import CodonAlignment
from wingman.models import (
    MANIFEST_COLUMNS,
    STATUS_FAILED,
    STATUS_OK,
    STATUS_SKIPPED,
    CdsRecord,
    PipelineResult,
)
from wingman.viewer.render import RenderOptions, choose_layout

WARNING, INFO = "warning", "info"

ABOUT = (
    f"**wingman {__version__}**, licence {__license__}. It comes with no warranty; see "
    "`LICENSE` and `THIRD_PARTY_NOTICES.md` in the source.\n\n"
    "Orthology is from the Alliance of Genome Resources. Sequences are from Ensembl, "
    "NCBI RefSeq, and FlyBase. The Run info tab lists the release of each for a run. "
    "Alignments are made with FAMSA (multiple) and Biopython (pairwise). Please cite "
    "the sources and tools you use."
)

# The manifest columns shown first in the table; the rest follow in manifest order.
LEADING_COLUMNS: tuple[str, ...] = (
    "species", "symbol", "status", "best", "best_reverse", "methods_matched_count",
    "methods_total", "cds_length", "protein_length", "qc_flags", "reason", "gene_id",
    "transcript_id", "seq_id",
)
_NUMERIC = ("methods_matched_count", "methods_total", "cds_length", "protein_length",
            "genetic_code")


def manifest_frame(result: PipelineResult) -> pd.DataFrame:
    """The manifest as a table, one line per manifest row, in manifest order.

    Counts and lengths are numbers so the table sorts them properly; an empty
    value is missing. The most useful columns come first.
    """
    order = [*LEADING_COLUMNS, *(c for c in MANIFEST_COLUMNS if c not in LEADING_COLUMNS)]
    frame = pd.DataFrame([row.values for row in result.rows], columns=list(MANIFEST_COLUMNS))
    for column in _NUMERIC:
        frame[column] = pd.to_numeric(frame[column], errors="coerce").astype("Int64")
    return frame[order]


def default_selection(result: PipelineResult) -> list[int]:
    """Positions of the manifest rows that have a CDS: the rows selected at first."""
    have = {record.seq_id for record in result.records}
    return [i for i, row in enumerate(result.rows) if row["seq_id"] in have]


def selected_records(result: PipelineResult, positions: Iterable[int]) -> list[CdsRecord]:
    """The records of the manifest rows at ``positions``, in manifest order.

    Positions outside the table and rows without a CDS are ignored.
    """
    by_id = {record.seq_id: record for record in result.records}
    chosen = sorted({p for p in positions if 0 <= p < len(result.rows)})
    return [by_id[result.rows[p]["seq_id"]] for p in chosen
            if result.rows[p]["seq_id"] in by_id]


def notices(result: PipelineResult) -> list[tuple[str, str]]:
    """``(level, text)`` messages about what the run could not get.

    Warnings: a CDS that failed to fetch, and a missing fly reference. Information:
    genes with nothing to fetch, species with no ortholog, zero orthologs.
    """
    out: list[tuple[str, str]] = []
    parameters = result.metadata.parameters
    wanted_reference = parameters.get("reference", "Y") == "Y"
    if wanted_reference and not any(r.role == "query" for r in result.records):
        out.append((WARNING, ("The D. melanogaster CDS could not be fetched. The first "
                             "selected sequence is used as the reference.")))
    for status, level, verb in ((STATUS_FAILED, WARNING, "failed"),
                                (STATUS_SKIPPED, INFO, "skipped")):
        rows = [row for row in result.rows if row["status"] == status]
        if rows:
            listing = "; ".join(f"{row['species']} {row['symbol'] or row['gene_id']} "
                                f"({row['reason'] or 'no reason recorded'})" for row in rows)
            out.append((level, f"{len(rows)} sequence(s) {verb}: {listing}"))
    orthologs = [row for row in result.rows if row["role"] != "query"]
    if not orthologs:
        out.append((INFO, (f"No orthologs were found for {result.resolved.symbol} at the "
                          f"{parameters.get('stringency', 'chosen')} filter.")))
    else:
        requested = [token for token in parameters.get("species", "").split(",") if token]
        found = {row["species"] for row in orthologs}
        missing = [token for token in requested if token not in found]
        if missing:
            out.append((INFO, "No ortholog in: " + ", ".join(missing) + "."))
    return out


def fit_notes(alignment: CodonAlignment, asked: RenderOptions, shown: RenderOptions,
              max_cells: int) -> list[str]:
    """What to tell the reader when ``viewer.render.fit_options`` changed the options.

    ``asked`` is what the controls say and ``shown`` what is drawn.
    """
    notes = []
    cells = len(alignment.rows) * alignment.n_columns
    was, now = choose_layout(alignment, asked), choose_layout(alignment, shown)
    if was != now:
        notes.append(
            f"This alignment has {cells:,} codon cells ({len(alignment.rows)} sequences by "
            f"{alignment.n_columns} columns), more than the {max_cells:,} that the {was} "
            "layout can draw at once, so a window of it is shown. Step through it with "
            "the first codon column, or download the whole alignment on the Downloads tab.")
    if now == "windowed" and shown.window_width < asked.window_width:
        notes.append(
            f"With {len(alignment.rows)} sequences the window is limited to "
            f"{shown.window_width} columns.")
    return notes


def qc_summary(records: Sequence[CdsRecord]) -> pd.DataFrame:
    """One line per QC flag: seq_id, species, symbol, flag, severity, detail."""
    lines = [
        {"seq_id": record.seq_id, "species": record.species.token,
         "symbol": record.mapping.symbol, "flag": flag.name, "severity": flag.severity,
         "detail": flag.detail}
        for record in records for flag in record.flags]
    return pd.DataFrame(lines, columns=["seq_id", "species", "symbol", "flag", "severity",
                                        "detail"])


def counts(result: PipelineResult) -> dict[str, int]:
    """Row counts for a headline: orthologs, sequences with a CDS, failed, skipped."""
    statuses = [row["status"] for row in result.rows]
    return {
        "orthologs": sum(1 for row in result.rows if row["role"] != "query"),
        "with_cds": statuses.count(STATUS_OK),
        "failed": statuses.count(STATUS_FAILED),
        "skipped": statuses.count(STATUS_SKIPPED),
    }


# ------------------------------------------------- a candidate chosen for an ambiguous query


def choice_applies(choice: Mapping[str, object] | None, text: str) -> bool:
    """Whether a remembered candidate choice is for ``text`` (exact, case-sensitive)."""
    return choice is not None and choice.get("typed") == text


def query_to_run(text: str, choice: Mapping[str, object] | None) -> str:
    """The query to give the pipeline for the typed ``text``.

    ``choice`` records that the user picked one gene for an ambiguous text
    (``{"typed": "Dl", "fbgn": "FBgn0000463", ...}``); the same text then runs that
    FBgn. Any other text runs as typed.
    """
    return str(choice["fbgn"]) if choice_applies(choice, text) else text


def choice_label(typed: str, symbol: str, fbgn: str) -> str:
    """``Dl → Delta (FBgn0000463)``: what was typed and the gene it stands for."""
    return f"{typed} \u2192 {symbol} ({fbgn})"


def sequence_view(record: CdsRecord) -> dict[str, object]:
    """What a single-sequence viewer needs for one record.

    ``seq`` is the CDS as fetched and ``protein`` is wingman's own translation with
    the record's genetic code. ``translations`` is the range a viewer may translate
    itself, and is empty when the viewer's standard-code translation would be wrong
    (a mitochondrial code, or selenocysteine at an in-frame TGA); ``note`` then says why.
    """
    analysis = record.analysis
    coding = 3 * len(analysis.codons)
    note = None
    if analysis.genetic_code != 1:
        note = (f"This CDS uses genetic code {analysis.genetic_code}, so the translation "
                "below is wingman's; the viewer's own would use the standard code.")
    elif analysis.sec_positions:
        note = ("This CDS has selenocysteine (U) at an in-frame TGA, so the translation "
                "below is wingman's; the viewer's own would show a stop.")
    translations = [] if note or not coding else [{"start": 0, "end": coding, "direction": 1}]
    return {
        "seq": analysis.cds_raw,
        "name": f"{record.species.token} {record.mapping.symbol}",
        "translations": translations,
        "protein": analysis.protein_display,
        "note": note,
    }
