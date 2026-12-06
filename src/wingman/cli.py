# SPDX-License-Identifier: GPL-3.0-or-later
"""The ``wingman`` command. A thin front end: all logic is in the package."""

from __future__ import annotations

import argparse
import re
import sys
import traceback
from pathlib import Path

from wingman import __license__, __version__
from wingman.align import GUIDE_TREES, AlignParams, align
from wingman.align.tree import MIN_ROWS as MIN_TREE_ROWS
from wingman.config import load_env
from wingman.http import CacheError, Client, HttpError
from wingman.models import (
    STATUS_OK,
    AmbiguousSymbol,
    PipelineOptions,
    PipelineResult,
    ResolveError,
)
from wingman.pipeline import run_pipeline
from wingman.reference import ReferenceError
from wingman.species import BY_TOKEN, ORTHOLOG_SPECIES
from wingman.viewer import RenderOptions
from wingman.viewer.flags import add_html_arguments, html_options
from wingman.viewer.render import MAX_FULL_CELLS, cell_count, html_megabytes
from wingman.writers import (
    write_alignment,
    write_alignment_html,
    write_batch_summary,
    write_outputs,
    write_tree,
)

EXIT_OK, EXIT_FAILED, EXIT_USAGE = 0, 1, 2
EXIT_INTERRUPTED = 130  # 128 + SIGINT, the shell's convention


def build_parser() -> argparse.ArgumentParser:
    tokens = [s.token for s in ORTHOLOG_SPECIES]
    parser = argparse.ArgumentParser(
        prog="wingman",
        description="Fetch ortholog CDSs for a Drosophila melanogaster gene.",
    )
    parser.add_argument("query", nargs="?", metavar="QUERY",
                        help="gene symbol, annotation ID (CG…), or FBgn")
    parser.add_argument("--batch", type=Path, metavar="FILE",
                        help="file with one query per line; # starts a comment")
    parser.add_argument("--species", nargs="+", choices=tokens, default=tokens, metavar="TOKEN",
                        help=f"ortholog species (default: all of {', '.join(tokens)})")
    parser.add_argument("--stringency", choices=["stringent", "all"], default="stringent",
                        help="Alliance orthology filter (default: stringent)")
    parser.add_argument("--orthologs", choices=["api", "file"], default="api",
                        help="where the ortholog list comes from: the Alliance API (default) "
                             "or the bulk orthology file in the reference directory "
                             "(stringent only; fetch it with download_reference.py --orthology)")
    parser.add_argument("--best-only", action="store_true",
                        help="keep only orthologs with the best score")
    parser.add_argument("--all-transcripts", action="store_true",
                        help="every protein-coding transcript, not just the selected one")
    parser.add_argument("--no-reference", action="store_true",
                        help="do not fetch the D. melanogaster CDS")
    parser.add_argument("--align", choices=["none", "msa", "pairwise"], default="none",
                        help="also write a codon-aware alignment: msa aligns every sequence, "
                             "pairwise aligns two (default: none)")
    parser.add_argument("--pair", nargs=2, metavar=("SEQID_A", "SEQID_B"),
                        help="the two sequences for --align pairwise, by seq_id "
                             "(default: the fly sequence and the first ortholog)")
    parser.add_argument("--guide-tree", choices=GUIDE_TREES, metavar="METHOD",
                        help=f"guide tree for --align msa: {', '.join(GUIDE_TREES)} "
                             f"(default: {AlignParams().guide_tree})")
    parser.add_argument("--gap-open", type=float, metavar="PENALTY",
                        help="gap opening penalty for --align pairwise, zero or positive "
                             f"(default: {-AlignParams().open_gap_score:g})")
    parser.add_argument("--gap-extend", type=float, metavar="PENALTY",
                        help="gap extension penalty for --align pairwise, zero or positive "
                             f"(default: {-AlignParams().extend_gap_score:g})")
    parser.add_argument("--html", action="store_true",
                        help="with --align, also write the alignment as a standalone HTML page")
    add_html_arguments(parser)
    parser.add_argument("--tree", action="store_true",
                        help="with --align msa, also write a quick distance tree of the "
                             "aligned proteins as SVG and Newick (three or more sequences; "
                             "a picture of similarity, not a phylogeny)")
    parser.add_argument("--out", type=Path, default=Path("."), metavar="DIR",
                        help="output directory (default: current directory)")
    parser.add_argument("--reference-dir", type=Path, metavar="DIR",
                        help="directory holding the FlyBase tables (default: "
                             "$WINGMAN_REFERENCE_DIR, else ./data if it exists, else the "
                             "per-user data directory)")
    parser.add_argument("--flybase-release", metavar="fb_YYYY_MM",
                        help="use this FlyBase release of the tables (default: newest present)")
    parser.add_argument("--cache-dir", type=Path, metavar="DIR",
                        help="HTTP cache directory (default: WINGMAN_CACHE_DIR or the user cache)")
    parser.add_argument("--refresh", action="store_true", help="ignore cached responses")
    parser.add_argument("--offline", action="store_true",
                        help="use only cached responses; fail on anything not cached")
    parser.add_argument("-v", "--verbose", action="store_true", help="show progress on stderr")
    parser.add_argument("--version", action="version",
                        version=f"wingman {__version__} (licence {__license__}; no warranty; "
                                "see LICENSE and THIRD_PARTY_NOTICES.md)")
    return parser


def read_batch(path: Path) -> list[str]:
    """Queries from a batch file, one per line.

    Blank lines are ignored. ``#`` starts a comment at the start of a line or
    after whitespace, so a symbol that contains ``#`` is left alone. Raises
    ``OSError`` or ``UnicodeDecodeError`` for a file that cannot be read as UTF-8.
    """
    queries = []
    for line in path.read_text(encoding="utf-8").splitlines():
        query = re.split(r"(?:^|\s)#", line, maxsplit=1)[0].strip()
        if query:
            queries.append(query)
    return queries


def _summary(result: PipelineResult) -> str:
    ok = sum(1 for row in result.rows if row["status"] == STATUS_OK)
    return (f"{result.query}: {result.resolved.symbol} ({result.fbgn}), "
            f"{len(result.rows)} rows, {ok} with a CDS")


def write_aligned(result: PipelineResult, mode: str, params: AlignParams | None,
                  pair: tuple[str, str] | None,
                  out: Path, html: RenderOptions | None = None, tree: bool = False) -> None:
    """Align ``result.records`` and write the aligned FASTA files, the HTML page
    if ``html`` (its display options) is given, and the distance tree if ``tree``.

    Raises ``ValueError`` for a pair that is not among the alignable records.
    """
    alignment = align(result.records, mode, params, pair=pair)
    for seq_id, reason in alignment.excluded:
        print(f"  not aligned: {seq_id} ({reason})")
    if len(alignment.rows) < 2:
        print(f"  no alignment: {len(alignment.rows)} alignable sequence(s)")
        return
    for path in write_alignment(alignment, result.fbgn, out).values():
        print(f"  {path}")
    if html is not None:
        kind = "multiple" if alignment.mode == "msa" else "pairwise"
        title = f"{result.resolved.symbol} ({result.fbgn}): {kind} codon alignment"
        if cell_count(alignment) > MAX_FULL_CELLS:
            print(f"  note: the HTML page holds {cell_count(alignment):,} codon cells, about "
                  f"{html_megabytes(alignment):.0f} MB; a browser may be slow to open it",
                  file=sys.stderr)
        print(f"  {write_alignment_html(alignment, result.fbgn, out, title, html)}")
    if tree:
        if len(alignment.rows) < MIN_TREE_ROWS:
            print(f"  no tree: it needs at least {MIN_TREE_ROWS} aligned sequences")
        else:
            for path in write_tree(alignment, result.fbgn, out).values():
                print(f"  {path}")
    print(f"  {alignment.mode}: {len(alignment.rows)} sequences, {alignment.n_columns} codon "
          f"columns; {alignment.aligner}")
    stats = alignment.pairwise
    if stats is not None:
        print(f"  identity {stats.identity_pct:.1f}% ({stats.identical}/{stats.length}), "
              f"similarity {stats.similarity_pct:.1f}%, gaps {stats.gaps}, "
              f"score {stats.score:g}")
    for warning in alignment.warnings:
        print(f"  warning: {warning}", file=sys.stderr)


def run_one(query: str, options: PipelineOptions, client: Client, out: Path,
            verbose: bool, mode: str = "none", params: AlignParams | None = None,
            pair: tuple[str, str] | None = None,
            html: RenderOptions | None = None, tree: bool = False) -> dict[str, str]:
    """Run one query and write its files. Returns a batch-summary entry; never raises
    for a problem with the query itself.

    Problems with the setup are raised, because they would fail every query:
    ``ReferenceError`` (tables missing or unreadable), ``CacheError``, and
    ``OSError`` from writing the files. Any other exception from the pipeline is
    a bug; it is reported as this query's failure, so a batch goes on, and
    ``verbose`` adds the traceback.
    """
    def progress(stage: str, done: int, total: int) -> None:
        if verbose:
            print(f"  {query}: {stage} {done}/{total}", file=sys.stderr)

    entry = {"query": query, "status": "failed", "fbgn": "", "symbol": "", "rows": "",
             "message": ""}
    try:
        result = run_pipeline(query, options, progress, client=client)
    except AmbiguousSymbol as e:
        print(f"error: {e}", file=sys.stderr)
        for c in e.candidates:
            print(f"  {c.fbgn}\t{c.symbol}\t({c.matched_by}: {c.matched_text})", file=sys.stderr)
        print("  re-run with the FBgn of the gene you mean", file=sys.stderr)
        return entry | {"status": "ambiguous", "message": str(e)}
    except (ResolveError, HttpError, ValueError) as e:
        print(f"error: {query}: {e}", file=sys.stderr)
        return entry | {"message": str(e)}
    except (ReferenceError, CacheError):
        raise
    except Exception as e:  # noqa: BLE001 - a bug; report it and keep a batch going
        message = f"unexpected {type(e).__name__}: {e}"
        print(f"error: {query}: {message}", file=sys.stderr)
        if verbose:
            traceback.print_exc()
        else:
            print("  run again with --verbose for the traceback", file=sys.stderr)
        return entry | {"message": message}
    paths = write_outputs(result, out)
    print(_summary(result))
    for path in paths.values():
        print(f"  {path}")
    if mode != "none":
        try:
            write_aligned(result, mode, params, pair, out, html, tree)
        except ValueError as e:
            print(f"error: {query}: {e}", file=sys.stderr)
            return entry | {"fbgn": result.fbgn, "symbol": result.resolved.symbol,
                            "rows": str(len(result.rows)), "message": f"alignment: {e}"}
    return entry | {"status": "ok", "fbgn": result.fbgn, "symbol": result.resolved.symbol,
                    "rows": str(len(result.rows))}


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if (args.query is None) == (args.batch is None):
        parser.error("give exactly one of QUERY or --batch FILE")
    if args.query is not None and not args.query.strip():
        parser.error("QUERY is empty")
    if args.offline and args.refresh:
        parser.error("--offline and --refresh cannot be combined")
    if args.pair is not None and args.align != "pairwise":
        parser.error("--pair needs --align pairwise")
    if args.guide_tree is not None and args.align != "msa":
        parser.error("--guide-tree needs --align msa")
    if (args.gap_open, args.gap_extend) != (None, None) and args.align != "pairwise":
        parser.error("--gap-open and --gap-extend need --align pairwise")
    try:
        params = AlignParams.from_penalties(args.guide_tree, args.gap_open, args.gap_extend)
    except ValueError as e:
        parser.error(f"--gap-open, --gap-extend: {e}")
    if args.tree and args.align != "msa":
        parser.error("--tree needs --align msa")
    if args.html and args.align == "none":
        parser.error("--html needs --align msa or --align pairwise")
    html = html_options(parser, args)
    if args.orthologs == "file" and args.stringency != "stringent":
        parser.error("--orthologs file holds the stringent set only; "
                     "--stringency all needs --orthologs api")
    if args.batch is None:
        queries = [args.query.strip()]
    else:
        if not args.batch.is_file():
            parser.error(f"batch file not found: {args.batch}")
        try:
            queries = read_batch(args.batch)
        except (OSError, UnicodeDecodeError) as e:
            parser.error(f"cannot read the batch file {args.batch} as UTF-8 text: {e}")
        if not queries:
            parser.error(f"the batch file has no queries: {args.batch}")
    load_env()

    options = PipelineOptions(
        species=tuple(BY_TOKEN[token] for token in dict.fromkeys(args.species)),
        stringency=args.stringency,
        orthology_source=args.orthologs,
        best_only=args.best_only,
        all_transcripts=args.all_transcripts,
        reference=not args.no_reference,
        reference_dir=args.reference_dir,
        flybase_release=args.flybase_release,
        cache_dir=args.cache_dir,
        refresh=args.refresh,
        offline=args.offline,
    )
    entries: list[dict[str, str]] = []
    try:
        # Before any request: an output directory that cannot be used fails at once.
        args.out.mkdir(parents=True, exist_ok=True)
        with Client(args.cache_dir, offline=args.offline, refresh=args.refresh) as client:
            pair = tuple(args.pair) if args.pair else None
            for query in queries:
                entries.append(run_one(query, options, client, args.out, args.verbose,
                                       args.align, params, pair, html, args.tree))
        if args.batch is not None:
            print(f"  {write_batch_summary(entries, args.out)}")
    except (ReferenceError, CacheError) as e:
        print(f"error: {e}", file=sys.stderr)
        return EXIT_FAILED
    except OSError as e:
        print(f"error: cannot write the output files in {args.out}: {e}", file=sys.stderr)
        return EXIT_FAILED
    except KeyboardInterrupt:
        print(f"interrupted after {len(entries)} of {len(queries)} queries; files already "
              "written are complete", file=sys.stderr)
        return EXIT_INTERRUPTED
    return EXIT_OK if all(e["status"] == "ok" for e in entries) else EXIT_FAILED


if __name__ == "__main__":
    sys.exit(main())
