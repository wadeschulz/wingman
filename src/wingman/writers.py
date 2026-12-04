# SPDX-License-Identifier: GPL-3.0-or-later
"""Write a PipelineResult to disk: FASTA, manifest, run log. SPEC.md section 3, Outputs.

Manifest layout: a block of ``# key: value`` lines, then the column line, then one
tab-separated line per row. Only the leading ``#`` lines are comments. A value may
itself contain ``#``, so readers must skip the leading block (``read_manifest``, or
``skiprows=manifest_header_lines(text)`` in pandas) rather than treat ``#`` as a
comment character anywhere in the file.
"""

from __future__ import annotations

import re
from pathlib import Path

from wingman.align import CodonAlignment
from wingman.align.tree import build_tree, newick
from wingman.models import MANIFEST_COLUMNS, CdsRecord, ManifestRow, PipelineResult
from wingman.viewer import RenderOptions, render_document, render_tree

FASTA_WIDTH = 60
NOT_APPLICABLE = "NA"  # header value for a field that has no value, e.g. best= on the query
PARAMETER_PREFIX = "param."
BATCH_COLUMNS: tuple[str, ...] = ("query", "status", "fbgn", "symbol", "rows", "message")

_WHITESPACE = re.compile(r"\s+")
_LINE_BREAKING = re.compile("[\t\n\r\v\f\x1c-\x1e\x85\u2028\u2029]+")


def _cell(value: object) -> str:
    """A value safe for one TSV cell or one log line: tabs and line breaks become a space."""
    return _LINE_BREAKING.sub(" ", str(value))


def _token(value: object) -> str:
    """A whitespace-free FASTA header value; an empty value becomes ``NA``."""
    return _WHITESPACE.sub("_", str(value).strip()) or NOT_APPLICABLE


# ------------------------------------------------------------------------------ FASTA


def fasta_header(record: CdsRecord, row: ManifestRow | None = None) -> str:
    """The header line for one record, without the leading ``>``.

    ``row`` is the manifest row with the same ``seq_id``. Orthology fields that are
    empty there (the query row), or all of them when ``row`` is None, are ``NA``.
    """
    values = row.values if row is not None else {}
    matched = values.get("methods_matched_count", "")
    total = values.get("methods_total", "")
    methods = f"{matched}/{total}" if matched and total else ""
    fields = (
        ("species", record.species.token),
        ("gene", record.mapping.gene_curie),
        ("symbol", record.mapping.symbol),
        ("transcript", record.choice.transcript_id),
        ("best", values.get("best", "")),
        ("best_rev", values.get("best_reverse", "")),
        ("methods", methods),
    )
    return " ".join([_token(record.seq_id), *(f"{key}={_token(value)}" for key, value in fields)])


def fasta_text(result: PipelineResult) -> str:
    """The CDS FASTA: one entry per record, with the header format of the spec.

    Sequences are wrapped at 60 columns. A record with an empty CDS is a header line only.
    """
    rows = {row["seq_id"]: row for row in result.rows if row["seq_id"]}
    lines: list[str] = []
    for record in result.records:
        lines.append(">" + fasta_header(record, rows.get(record.seq_id)))
        cds = record.cds
        lines.extend(cds[i : i + FASTA_WIDTH] for i in range(0, len(cds), FASTA_WIDTH))
    return "".join(line + "\n" for line in lines)


# --------------------------------------------------------------------------- manifest


def header_metadata(result: PipelineResult) -> dict[str, str]:
    """The run description shared by the manifest header block and the log, in order.

    Run parameters are keyed ``param.{name}``.
    """
    meta = result.metadata
    header = {
        "wingman_version": meta.tool_version,
        "alliance_release": meta.alliance_release,
        "ensembl_release": meta.ensembl_release,
        "ensembl_genomes_release": meta.ensembl_genomes_release,
        "flybase_release": meta.flybase_release,
        "retrieved": meta.retrieved,
        "query": result.query,
        "query_fbgn": result.resolved.fbgn,
        "query_symbol": result.resolved.symbol,
    }
    for name, value in meta.parameters.items():
        header[PARAMETER_PREFIX + _WHITESPACE.sub("_", str(name)).replace(":", "_")] = value
    return {key: _cell(value).strip() for key, value in header.items()}


def manifest_text(result: PipelineResult) -> str:
    """The manifest TSV: a ``#`` header block, the column line, one line per row."""
    lines = [f"# {key}: {value}".rstrip() for key, value in header_metadata(result).items()]
    lines.append("\t".join(MANIFEST_COLUMNS))
    for row in result.rows:
        lines.append("\t".join(_cell(row.values.get(column, "")) for column in MANIFEST_COLUMNS))
    return "".join(line + "\n" for line in lines)


def manifest_header_lines(text: str) -> int:
    """How many leading ``#`` lines a manifest has: the ``skiprows`` value for pandas."""
    count = 0
    for line in text.split("\n"):
        if not line.startswith("#"):
            break
        count += 1
    return count


def read_manifest(text: str) -> tuple[dict[str, str], list[dict[str, str]]]:
    """Parse a manifest into its header metadata and its rows (column name to value).

    Raises ValueError if the column line is missing or a row has the wrong field count.
    """
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    n_header = manifest_header_lines(text)
    metadata: dict[str, str] = {}
    for line in lines[:n_header]:
        key, _, value = line[1:].partition(":")
        metadata[key.strip()] = value.strip()
    if len(lines) <= n_header:
        raise ValueError("manifest has no column line")
    columns = lines[n_header].split("\t")
    rows: list[dict[str, str]] = []
    for number, line in enumerate(lines[n_header + 1 :], start=n_header + 2):
        cells = line.split("\t")
        if len(cells) != len(columns):
            raise ValueError(
                f"manifest line {number}: {len(cells)} fields, expected {len(columns)}"
            )
        rows.append(dict(zip(columns, cells, strict=True)))
    return metadata, rows


# -------------------------------------------------------------------------------- log


def log_text(result: PipelineResult) -> str:
    """The run log: releases, query and parameters as ``key: value``, then the log lines."""
    lines = [f"{key}: {value}".rstrip() for key, value in header_metadata(result).items()]
    lines.append("")
    lines.extend(_cell(line) for line in result.log)
    return "".join(line + "\n" for line in lines)


# ------------------------------------------------------------------------------ files


def _write(path: Path, text: str) -> Path:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return path


def write_outputs(result: PipelineResult, out_dir: Path) -> dict[str, Path]:
    """Write ``{FBgn}_ortholog_cds.fasta``, ``{FBgn}_manifest.tsv`` and ``{FBgn}_run.log``.

    Returns ``{"fasta": path, "manifest": path, "log": path}``.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fbgn = result.fbgn
    return {
        "fasta": _write(out_dir / f"{fbgn}_ortholog_cds.fasta", fasta_text(result)),
        "manifest": _write(out_dir / f"{fbgn}_manifest.tsv", manifest_text(result)),
        "log": _write(out_dir / f"{fbgn}_run.log", log_text(result)),
    }


def write_batch_summary(entries: list[dict[str, str]], out_dir: Path) -> Path:
    """Write ``batch_summary.tsv`` with columns query, status, fbgn, symbol, rows, message.

    A key missing from an entry is written as an empty string.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(BATCH_COLUMNS)]
    for entry in entries:
        lines.append("\t".join(_cell(entry.get(column, "")) for column in BATCH_COLUMNS))
    return _write(out_dir / "batch_summary.tsv", "".join(line + "\n" for line in lines))


# ------------------------------------------------------------------ aligned FASTA


def _aligned_fasta(alignment: CodonAlignment, attribute: str) -> str:
    lines = []
    for row in alignment.rows:
        header = " ".join([_token(row.seq_id), f"species={_token(row.record.species.token)}",
                           f"symbol={_token(row.record.mapping.symbol)}"])
        sequence = getattr(row, attribute)
        lines.append(f">{header}")
        lines += [sequence[i:i + FASTA_WIDTH] for i in range(0, len(sequence), FASTA_WIDTH)]
    return "".join(f"{line}\n" for line in lines)


def protein_aligned_text(alignment: CodonAlignment) -> str:
    """The aligned proteins in display characters (``*``, ``U`` and ``X`` kept), ``-`` gaps."""
    return _aligned_fasta(alignment, "protein_aligned")


def codon_aligned_text(alignment: CodonAlignment) -> str:
    """The aligned CDSs: three nucleotides per column, ``---`` for a gap.

    The terminal stop codon and any leftover bases are not part of the alignment.
    """
    return _aligned_fasta(alignment, "codons_aligned")


def alignment_stem(alignment: CodonAlignment, fbgn: str) -> str:
    """``{FBgn}`` for an MSA, ``{FBgn}_{seqidA}_vs_{seqidB}`` for a pairwise alignment."""
    if alignment.mode == "pairwise" and len(alignment.rows) == 2:
        return f"{fbgn}_{alignment.rows[0].seq_id}_vs_{alignment.rows[1].seq_id}"
    return fbgn


def write_alignment(alignment: CodonAlignment, fbgn: str, out_dir: Path) -> dict[str, Path]:
    """Write ``{stem}_protein_aligned.fasta`` and ``{stem}_codon_aligned.fasta``.

    Returns ``{"protein": path, "codon": path}``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = alignment_stem(alignment, fbgn)
    paths = {"protein": out_dir / f"{stem}_protein_aligned.fasta",
             "codon": out_dir / f"{stem}_codon_aligned.fasta"}
    paths["protein"].write_text(protein_aligned_text(alignment), encoding="utf-8", newline="\n")
    paths["codon"].write_text(codon_aligned_text(alignment), encoding="utf-8", newline="\n")
    return paths


def write_tree(alignment: CodonAlignment, fbgn: str, out_dir: Path) -> dict[str, Path]:
    """Write ``{stem}_tree.svg`` (the picture) and ``{stem}_tree.nwk`` (Newick).

    Returns ``{"svg": path, "newick": path}``. Raises ``ValueError`` if the
    alignment is not an MSA of at least three rows.
    """
    tree = build_tree(alignment)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = alignment_stem(alignment, fbgn)
    return {"svg": _write(out_dir / f"{stem}_tree.svg", render_tree(tree) + "\n"),
            "newick": _write(out_dir / f"{stem}_tree.nwk", newick(tree) + "\n")}


def write_alignment_html(alignment: CodonAlignment, fbgn: str, out_dir: Path,
                         title: str | None = None,
                         options: RenderOptions | None = None) -> Path:
    """Write ``{stem}_alignment.html``: a standalone page with the whole alignment.

    The layout is wrapped (blocks of 30 codons) unless ``options`` says otherwise.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = alignment_stem(alignment, fbgn)
    text = render_document(alignment, options, title or f"{stem} alignment")
    return _write(out_dir / f"{stem}_alignment.html", text)
