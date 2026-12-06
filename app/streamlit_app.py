# SPDX-License-Identifier: GPL-3.0-or-later
"""The wingman Streamlit app. A thin front end: all logic is in the package.

Run with ``streamlit run app/streamlit_app.py``.
"""

from __future__ import annotations

import traceback
from pathlib import Path

import streamlit as st

from wingman import summary
from wingman.align import CodonAlignment, align, alignment_key, reorder
from wingman.align.tree import Tree, build_tree, tree_available, tree_order, tree_problem
from wingman.config import app_settings, load_env, pipeline_options
from wingman.http import CacheError, CacheMiss, HttpError
from wingman.models import (
    AmbiguousSymbol,
    CdsRecord,
    PipelineResult,
    ResolveError,
)
from wingman.pipeline import run_pipeline
from wingman.reference import ReferenceError
from wingman.species import BY_TOKEN, ORTHOLOG_SPECIES
from wingman.viewer import RenderOptions, colors, render, render_document
from wingman.viewer.msa_overview import overview_document, page_height
from wingman.viewer.render import (
    MAX_FULL_CELLS,
    MIN_WINDOW_WIDTH,
    WINDOW_WIDTH,
    cell_count,
    choose_layout,
    fit_options,
    html_megabytes,
)
from wingman.viewer.tree import TREE_CAPTION, tree_document
from wingman.writers import (
    alignment_stem,
    codon_aligned_text,
    fasta_text,
    log_text,
    manifest_text,
    protein_aligned_text,
)

ASSETS = Path(__file__).resolve().parents[1] / "assets"
TOKENS = [species.token for species in ORTHOLOG_SPECIES]
TABS = ("Orthologs", "Alignment", "Downloads", "Run info")
VIEWS = {"codon": "Codons", "overview": "Overview", "sequence": "Single sequence",
         "tree": "Tree"}
MSA_SCRIPT_URL = "/app/static/msa/msa.js"  # served from app/static (enableStaticServing)
STAGES = {
    "resolve": "Resolving the query",
    "orthologs": "Finding orthologs",
    "idmap": "Mapping genes to sequence sources",
    "transcripts": "Choosing transcripts",
    "cds": "Fetching coding sequences",
}
MODES = {"msa": "Multiple (all selected)", "pairwise": "Pairwise (two sequences)"}
LAYOUTS = {"auto": "Automatic", "scroll": "Scroll", "wrapped": "Wrapped",
           "windowed": "Windowed"}
ROWS_SHOWN = {"both": "Nucleotides and amino acids", "aa": "Amino acids only",
              "nt": "Nucleotides only"}
COMPARE = {"all": "All residues", "differences": "Differences from the reference"}
LEVELS = {"aa": "Amino acid", "codon": "Codon"}
SCHEMES = {"clustal": "Clustal-like", "hydrophobicity": "Hydrophobicity",
           "colorblind": "Colour-blind safe", "none": "None"}
DEFAULTS = {
    "query": "", "species": TOKENS, "stringency": "stringent", "best_only": False,
    "all_transcripts": False, "refresh": False, "orthologs_file": False,
    "no_reference": False, "running": False, "pending": None, "result": None,
    "error": None, "run_id": 0, "selected": (), "choice": None, "shown_as": None,
    "mode": "msa", "layout": "auto", "rows_shown": "both", "compare": "all", "level": "aa",
    "scheme": "clustal", "nucleotide_colours": False, "highlight": False, "threshold": 80,
    "window_start": 1, "window_width": WINDOW_WIDTH,
    "view": "codon", "overview_logo": True, "tree_order": False,
}
# Widget keys of the Alignment tab (see keep_alignment_state).
ALIGNMENT_KEYS = (
    "mode", "pair_a", "pair_b", "view", "layout", "rows_shown", "compare", "level", "scheme",
    "nucleotide_colours", "highlight", "threshold", "window_start", "window_width",
    "overview_logo", "sequence_id", "tree_order",
)


# ------------------------------------------------------------------------------- run


def start_run(pick: tuple[str, str] | None = None) -> None:
    """Button callback: queue a run with the sidebar's current values.

    ``pick`` is the ``(fbgn, symbol)`` of a candidate chosen for an ambiguous query. The
    text box keeps what was typed; the choice is remembered for that text, so a later
    plain Run of the same text runs the chosen gene again.
    """
    state = st.session_state
    if pick is not None:
        error = state.error or {}
        state.query = error.get("query", state.query)  # the text the candidates are for
        state.choice = {"typed": state.query.strip(), "fbgn": pick[0], "symbol": pick[1],
                        "candidates": error.get("candidates", [])}
    text = state.query.strip()
    if not text:
        state.error = {"kind": "input", "message": "Enter a gene symbol, annotation ID, "
                                                    "or FBgn."}
        return
    if not state.species:
        state.error = {"kind": "input", "message": "Choose at least one species."}
        return
    if not summary.choice_applies(state.choice, text):
        state.choice = None
    state.error = None
    state.pending = {
        "query": summary.query_to_run(text, state.choice), "typed": text,
        "species": tuple(state.species), "stringency": state.stringency,
        "best_only": state.best_only, "all_transcripts": state.all_transcripts,
        "refresh": state.refresh, "orthologs_file": state.orthologs_file,
        "reference": not state.no_reference,
    }
    state.refresh = False  # one run only, like the CLI's --refresh
    state.running = True


def choose_again() -> None:
    """Button callback: forget the remembered candidate and offer the candidates again."""
    state = st.session_state
    choice, state.choice = state.choice, None
    if choice and choice["candidates"]:
        state.error = {"kind": "ambiguous", "query": choice["typed"],
                       "candidates": choice["candidates"]}


def stringency_changed() -> None:
    """Radio callback: the bulk orthology file holds the stringent set only."""
    if st.session_state.stringency != "stringent":
        st.session_state.orthologs_file = False


def execute_run() -> None:
    """Run the queued query, store the result or the error, and rerun the script."""
    state = st.session_state
    pending = state.pending
    query, typed = pending["query"], pending["typed"]
    options = pipeline_options(
        app_settings(), species=pending["species"], stringency=pending["stringency"],
        best_only=pending["best_only"], all_transcripts=pending["all_transcripts"],
        refresh=pending["refresh"], orthologs_file=pending["orthologs_file"],
        reference=pending["reference"],
    )
    result, error = None, None
    with st.status(f"Running {typed}", expanded=True) as status:
        def progress(stage: str, done: int, total: int) -> None:
            label = STAGES.get(stage, stage)
            count = f" ({done}/{total})" if total > 1 else ""
            # Without expanded=True an update closes the box and hides the lines below.
            status.update(label=f"{label}{count}", expanded=True)
            if done >= total:
                status.write(f"{label}: done")

        try:
            result = run_pipeline(query, options, progress)
            status.update(label="Finished", state="complete")
        except AmbiguousSymbol as e:
            error = {"kind": "ambiguous", "message": str(e), "query": typed,
                     "candidates": [(c.fbgn, c.symbol, c.matched_by, c.matched_text)
                                    for c in e.candidates]}
        except ResolveError as e:
            error = {"kind": "unresolved", "message": str(e)}
        except (ReferenceError, CacheError) as e:
            error = {"kind": "setup", "message": str(e)}
        except CacheMiss as e:
            error = {"kind": "offline", "message": f"{query}: {e}"}
        except (HttpError, ValueError) as e:
            error = {"kind": "failed", "message": f"{query}: {e}"}
        except Exception as e:  # noqa: BLE001 - a bug: say so, and leave the form usable
            error = {"kind": "bug", "message": f"{query}: {type(e).__name__}: {e}"}
            traceback.print_exc()
        if error is not None:
            status.update(label=f"{typed}: stopped", state="error", expanded=False)
    state.result, state.error = result, error
    state.shown_as = None
    if result is not None and query != typed:
        state.shown_as = summary.choice_label(typed, result.resolved.symbol, result.fbgn)
    state.running, state.pending = False, None
    state.run_id += 1
    state.selected = ()
    st.rerun()


# --------------------------------------------------------------------------- sidebar


def species_label(token: str) -> str:
    binomial = BY_TOKEN[token].ensembl_name.replace("_", " ").capitalize()
    return f"{token} ({binomial})"


def sidebar() -> None:
    state = st.session_state
    busy = state.running
    settings = app_settings()
    with st.sidebar:
        st.text_input("Gene", key="query", disabled=busy,
                      placeholder="Cdk1, CG5363, or FBgn0004106",
                      help="A D. melanogaster gene symbol, annotation ID, or FBgn. "
                           "Symbols are case-sensitive.")
        choice = state.choice
        if summary.choice_applies(choice, state.query.strip()):
            st.caption(summary.choice_label(choice["typed"], choice["symbol"],
                                            choice["fbgn"]))
            st.button("Choose another gene", key="choose_again", on_click=choose_again,
                      disabled=busy, type="tertiary",
                      icon=":material/swap_horiz:")
        st.multiselect("Species", TOKENS, key="species", disabled=busy,
                       format_func=species_label)
        st.radio("Orthology filter", ["stringent", "all"], key="stringency", horizontal=True,
                 disabled=busy, on_change=stringency_changed, help="The Alliance's stringent set, or every predicted "
                                     "ortholog.")
        st.checkbox("Best-scoring orthologs only", key="best_only", disabled=busy)
        st.checkbox("All protein-coding transcripts", key="all_transcripts", disabled=busy,
                    help="Every protein-coding transcript of each gene instead of the "
                         "canonical one.")
        with st.expander("Advanced", key="advanced"):
            st.checkbox("Ignore the cache (one run)", key="refresh",
                        disabled=busy or settings.offline,
                        help="Fetch every response again and replace the cached copies. "
                             "Applies to one run. Not available offline.")
            st.checkbox("Orthologs from the bulk file", key="orthologs_file",
                        disabled=busy or state.stringency != "stringent",
                        help="Take the ortholog list from the bulk orthology file in the "
                             "reference directory instead of the Alliance API. The file "
                             "holds the stringent set only and can lag the site. Fetch it "
                             "with scripts/download_reference.py --orthology.")
            st.checkbox("Leave out the fly reference", key="no_reference", disabled=busy,
                        help="Do not fetch the D. melanogaster CDS. The first selected "
                             "sequence becomes the reference of the alignment.")
        st.button("Run", type="primary", key="run", on_click=start_run, disabled=busy,
                  width="stretch")
        if settings.offline:
            st.caption("Offline: only cached responses are used.")
        with st.expander("About"):
            st.markdown(summary.ABOUT)


# ---------------------------------------------------------------------------- errors


def show_error(error: dict) -> None:
    kind = error["kind"]
    if kind == "ambiguous":
        st.warning("That name fits more than one gene. Choose the one you mean.")
        for fbgn, symbol, matched_by, matched_text in error["candidates"]:
            st.button(f"{symbol} ({fbgn})", key=f"pick_{fbgn}", on_click=start_run,
                      args=((fbgn, symbol),), disabled=st.session_state.running,
                      help=f"Matched by {matched_by.replace('_', ' ')}: {matched_text}")
    elif kind == "input":
        st.info(error["message"])
    elif kind == "unresolved":
        st.error(f"{error['message']}. Check the spelling and the capitalisation, or use "
                 "the FBgn.")
    elif kind == "offline":
        st.error("The app is offline (WINGMAN_OFFLINE) and this query needs a response that "
                 "is not in the cache. Run it once online, or choose a gene that has been "
                 f"run before. Detail: {error['message']}")
    elif kind == "failed":
        st.error(f"The run did not finish: {error['message']}. If a data source was "
                 "unreachable, press Run again; responses already fetched are cached.")
    elif kind == "bug":
        st.error(f"The run stopped on an unexpected error: {error['message']}. This is a "
                 "bug in wingman; the terminal running the app has the details.")
    else:
        st.error(error["message"])


# ------------------------------------------------------------------------- alignment


@st.cache_data(show_spinner="Aligning", max_entries=64)
def cached_align(key: str, _records: list[CdsRecord], mode: str,
                 pair: tuple[str, str] | None) -> CodonAlignment:
    """``align()`` cached on ``alignment_key``; ``key`` covers records, mode and pair."""
    return align(_records, mode, pair=pair)


@st.cache_data(show_spinner=False, max_entries=64,
               hash_funcs={CodonAlignment: lambda a: tuple(r.protein_aligned for r in a.rows)
                           + tuple(r.seq_id for r in a.rows)})
def cached_tree(alignment: CodonAlignment) -> Tree:
    """``build_tree()`` cached on the aligned proteins and their IDs."""
    return build_tree(alignment)


def selection() -> list[CdsRecord]:
    result: PipelineResult = st.session_state.result
    by_id = {record.seq_id: record for record in result.records}
    return [by_id[seq_id] for seq_id in st.session_state.selected if seq_id in by_id]


def label(record: CdsRecord) -> str:
    return f"{record.species.token} {record.mapping.symbol} ({record.seq_id})"


def current_pair(records: list[CdsRecord]) -> tuple[str, str] | None:
    """The pair chosen for pairwise mode, or the default: the reference and the next row."""
    state = st.session_state
    ids = [record.seq_id for record in records]
    first = next((r.seq_id for r in records if r.role == "query"), ids[0])
    if state.get("pair_a") not in ids:
        state.pair_a = first
    if state.get("pair_b") not in ids or state.pair_b == state.pair_a:
        state.pair_b = next(seq_id for seq_id in ids if seq_id != state.pair_a)
    return (state.pair_a, state.pair_b)


def current_alignment(records: list[CdsRecord]) -> CodonAlignment | None:
    """The alignment for the current selection, mode and pair; None below two rows."""
    if len(records) < 2:
        return None
    mode = st.session_state.mode
    pair = current_pair(records) if mode == "pairwise" else None
    alignment = cached_align(alignment_key(records, mode, pair=pair), records, mode, pair)
    if st.session_state.tree_order and tree_available(alignment):
        alignment = reorder(alignment, tree_order(alignment, cached_tree(alignment)))
    return alignment


def render_options(*, export: bool = False) -> RenderOptions:
    state = st.session_state
    return RenderOptions(
        layout="wrapped" if export else None if state.layout == "auto" else state.layout,
        rows_shown=state.rows_shown, compare=state.compare, difference_level=state.level,
        scheme=state.scheme, nucleotide_colours=state.nucleotide_colours,
        identity_threshold=state.threshold / 100 if state.highlight else None,
        window_start=int(state.window_start), window_width=int(state.window_width),
        header=export, notes=export,
    )


def keep_alignment_state() -> None:
    """Re-assign the Alignment tab's widget values so Streamlit does not drop them.

    A value is dropped when its widget is not drawn in a run. Inside the tab that
    happens on every switch between views, and a fragment rerun does not pass
    through ``main``, so the tab does this itself as well.
    """
    state = st.session_state
    for key in ALIGNMENT_KEYS:
        if key in state:
            state[key] = state[key]


@st.fragment
def alignment_tab() -> None:
    state = st.session_state
    keep_alignment_state()
    records = selection()
    if len(records) < 2:
        st.info("Select at least two sequences on the Orthologs tab to align them.")
        return
    by_id = {record.seq_id: record for record in records}
    ids = list(by_id)

    st.segmented_control("Alignment", list(MODES), key="mode", required=True,
                         format_func=MODES.get)
    if state.mode == "pairwise":
        current_pair(records)
        left, right = st.columns(2)
        left.selectbox("Sequence A (reference)", ids, key="pair_a",
                       format_func=lambda seq_id: label(by_id[seq_id]))
        right.selectbox("Sequence B", [seq_id for seq_id in ids if seq_id != state.pair_a],
                        key="pair_b", format_func=lambda seq_id: label(by_id[seq_id]))
    alignment = current_alignment(records)
    if len(alignment.rows) < 2:
        st.info("Fewer than two of the selected sequences can be aligned. Select more "
                "rows on the Orthologs tab.")
        for seq_id, reason in alignment.excluded:
            st.caption(f"Not aligned: {seq_id} ({reason.replace('_', ' ')})")
        return

    st.caption(f"{len(alignment.rows)} sequences, {alignment.n_columns} codon columns. "
               f"{alignment.aligner}.")
    stats = alignment.pairwise
    if stats is not None:
        cells = st.columns(5)
        cells[0].metric("Identity", f"{stats.identity_pct:.1f}%",
                        help=f"{stats.identical} of {stats.length} columns. Over the "
                             f"{stats.aligned} aligned columns: "
                             f"{stats.identity_aligned_pct:.1f}%.")
        cells[1].metric("Similarity", f"{stats.similarity_pct:.1f}%",
                        help="Columns with a positive BLOSUM62 score, identities included.")
        cells[2].metric("Gaps", f"{stats.gaps}", help=f"In {stats.gap_openings} openings.")
        cells[3].metric("Score", f"{stats.score:g}")
        cells[4].metric("Coverage A / B", f"{stats.coverage_a:.0%} / {stats.coverage_b:.0%}",
                        help="Share of each sequence that is aligned to the other.")
    for warning in alignment.warnings:
        st.warning(warning)
    for seq_id, reason in alignment.excluded:
        st.caption(f"Not aligned: {seq_id} ({reason.replace('_', ' ')})")

    st.segmented_control("View", list(VIEWS), key="view", required=True,
                         format_func=VIEWS.get)
    if state.view == "overview":
        overview_view(alignment)
    elif state.view == "sequence":
        sequence_view(alignment)
    elif state.view == "tree":
        tree_view(alignment)
    else:
        codon_view(alignment)


def codon_view(alignment: CodonAlignment) -> None:
    state = st.session_state
    with st.expander("Display", expanded=True):
        top = st.columns(4)
        top[0].selectbox("Layout", list(LAYOUTS), key="layout", format_func=LAYOUTS.get)
        top[1].selectbox("Rows", list(ROWS_SHOWN), key="rows_shown",
                         format_func=ROWS_SHOWN.get)
        top[2].selectbox("Compare", list(COMPARE), key="compare", format_func=COMPARE.get)
        top[3].selectbox("Difference level", list(LEVELS), key="level",
                         format_func=LEVELS.get, disabled=state.compare != "differences")
        bottom = st.columns(4)
        bottom[0].selectbox("Amino-acid colours", list(colors.SCHEMES), key="scheme",
                            format_func=SCHEMES.get)
        bottom[1].toggle("Nucleotide colours", key="nucleotide_colours")
        bottom[2].toggle("Highlight conserved columns", key="highlight")
        bottom[3].slider("Identity at least (%)", 50, 100, key="threshold", step=5,
                         disabled=not state.highlight)
        asked = render_options()
        options = fit_options(alignment, asked, MAX_FULL_CELLS)
        if choose_layout(alignment, options) == "windowed":
            window = st.columns(4)
            window[0].number_input("First codon column", 1, max(alignment.n_columns, 1),
                                   key="window_start")
            window[1].number_input("Columns shown", MIN_WINDOW_WIDTH, 1000,
                                   key="window_width", step=10)
            asked = render_options()
            options = fit_options(alignment, asked, MAX_FULL_CELLS)
    for note in summary.fit_notes(alignment, asked, options, MAX_FULL_CELLS):
        st.info(note)
    st.html(render(alignment, options))
    st.caption("Greyed columns are unreliable. Hover over a codon for its details. Large "
               "insertions or deletions between species can be isoform differences.")


def overview_view(alignment: CodonAlignment) -> None:
    """The protein alignment in the BioJS MSAViewer: logo, conservation, one letter a column."""
    left, right = st.columns(2)
    left.selectbox("Amino-acid colours", list(colors.SCHEMES), key="scheme",
                   format_func=SCHEMES.get)
    right.toggle("Sequence logo", key="overview_logo")
    page = overview_document(alignment, script_src=MSA_SCRIPT_URL,
                             scheme=st.session_state.scheme,
                             logo=st.session_state.overview_logo)
    st.iframe(page, height=page_height(len(alignment.rows), st.session_state.overview_logo))
    st.caption("The same rows, order, and names as the codon view, one amino acid per "
               "column. Drag the alignment or use the sliders to scroll: Columns moves "
               "sideways, and Rows appears when there are more sequences than fit.")


def sequence_view(alignment: CodonAlignment) -> None:
    """One sequence on its own: the CDS with its translation (st-seqviz, optional)."""
    by_id = {row.seq_id: row.record for row in alignment.rows}
    ids = list(by_id)
    if st.session_state.get("sequence_id") not in ids:
        st.session_state.sequence_id = ids[0]
    seq_id = st.selectbox("Sequence", ids, key="sequence_id",
                          format_func=lambda seq_id: label(by_id[seq_id]))
    view = summary.sequence_view(by_id[seq_id])
    try:
        from st_seqviz import SeqViz
    except ImportError:
        SeqViz = None
        st.info("The sequence viewer needs the optional package st-seqviz "
                "(pip install 'wingman[seqviz]'). The sequences are shown as text.")
    if view["note"]:
        st.caption(view["note"])
    if SeqViz is not None:
        SeqViz(seq=view["seq"], name=view["name"], viewer="linear",
               translations=view["translations"], show_complement=False,
               disable_external_fonts=True, style={"height": "420px", "width": "100%"},
               key=f"seqviz_{seq_id}")
    else:
        st.code(view["seq"], language=None, wrap_lines=True)
    st.markdown(f"**Translation** ({len(view['protein'])} residues)")
    st.code(view["protein"], language=None, wrap_lines=True)


def tree_view(alignment: CodonAlignment) -> None:
    """A quick distance tree of the aligned proteins; it can also order the rows."""
    problem = tree_problem(alignment)
    if problem is not None:
        st.info(problem)
        return
    # An iframe, not st.html: st.html's sanitiser removes <svg>.
    st.iframe(tree_document(cached_tree(alignment)))
    st.caption(TREE_CAPTION)
    st.toggle("Order rows by tree", key="tree_order",
              help="Applies to the codon view, the overview, and the downloads. The "
                   "reference stays first.")


# ------------------------------------------------------------------------------ tabs


def orthologs_tab(result: PipelineResult) -> None:
    frame = summary.manifest_frame(result)
    event = st.dataframe(
        frame, key=f"rows_{st.session_state.run_id}", hide_index=True,
        on_select="rerun", selection_mode="multi-row", placeholder="",
        selection_default={"selection": {"rows": summary.default_selection(result)}},
    )
    records = summary.selected_records(result, event.selection.rows)
    st.session_state.selected = tuple(record.seq_id for record in records)
    with_cds = len(result.records)
    st.caption(f"{len(records)} of {with_cds} sequences selected for the alignment. Tick or "
               "untick rows to change the selection; rows without a CDS cannot be aligned.")
    if len(records) < 2:
        st.info("Select at least two sequences to align them.")


def downloads_tab(result: PipelineResult) -> None:
    fbgn = result.fbgn
    st.download_button("CDS FASTA", lambda: fasta_text(result), key="dl_fasta",
                       file_name=f"{fbgn}_ortholog_cds.fasta", mime="text/plain",
                       on_click="ignore")
    st.download_button("Manifest (TSV)", lambda: manifest_text(result), key="dl_manifest",
                       file_name=f"{fbgn}_manifest.tsv", mime="text/tab-separated-values",
                       on_click="ignore")
    st.download_button("Run log", lambda: log_text(result), key="dl_log",
                       file_name=f"{fbgn}_run.log", mime="text/plain", on_click="ignore")
    alignment = current_alignment(selection())
    if alignment is None or len(alignment.rows) < 2:
        st.info("Select at least two sequences on the Orthologs tab to download an "
                "alignment.")
        return
    stem = alignment_stem(alignment, fbgn)
    kind = "multiple" if alignment.mode == "msa" else "pairwise"
    options = render_options(export=True)
    title = f"{result.resolved.symbol} ({fbgn}): {kind} codon alignment"
    st.caption(f"The alignment as shown on the Alignment tab: {kind}, "
               f"{len(alignment.rows)} sequences.")
    st.download_button("Aligned proteins (FASTA)", lambda: protein_aligned_text(alignment),
                       key="dl_protein", file_name=f"{stem}_protein_aligned.fasta",
                       mime="text/plain", on_click="ignore")
    st.download_button("Aligned codons (FASTA)", lambda: codon_aligned_text(alignment),
                       key="dl_codon", file_name=f"{stem}_codon_aligned.fasta",
                       mime="text/plain", on_click="ignore")
    if cell_count(alignment) > MAX_FULL_CELLS:
        st.caption(f"The HTML page holds the whole alignment ({cell_count(alignment):,} codon "
                   f"cells), about {html_megabytes(alignment):.0f} MB; a browser may be slow "
                   "to open it. The FASTA files are small.")
    st.download_button("Alignment (standalone HTML)",
                       lambda: render_document(alignment, options, title), key="dl_html",
                       file_name=f"{stem}_alignment.html", mime="text/html",
                       on_click="ignore")


def run_info_tab(result: PipelineResult) -> None:
    meta = result.metadata
    st.markdown("**Data releases**")
    st.table({
        "Source": ["wingman", "Alliance", "Ensembl", "Ensembl Genomes", "FlyBase",
                   "Retrieved"],
        "Version": [meta.tool_version, meta.alliance_release, meta.ensembl_release,
                    meta.ensembl_genomes_release, meta.flybase_release, meta.retrieved],
    })
    st.markdown("**Parameters**")
    st.table({"Parameter": list(meta.parameters), "Value": list(meta.parameters.values())})
    st.markdown("**QC flags**")
    flags = summary.qc_summary(result.records)
    if flags.empty:
        st.caption("No sequence has a QC flag.")
    else:
        st.dataframe(flags, hide_index=True, key="qc_flags")
    with st.expander("Run log"):
        st.code("\n".join(result.log), language=None)


def show_result(result: PipelineResult) -> None:
    count = summary.counts(result)
    st.subheader(f"{result.resolved.symbol} ({result.fbgn})")
    if st.session_state.shown_as:
        st.caption(f"Query: {st.session_state.shown_as}")
    st.caption(f"{count['orthologs']} ortholog rows, {count['with_cds']} sequences with a "
               f"CDS, {count['failed']} failed, {count['skipped']} skipped.")
    for level, text in summary.notices(result):
        (st.warning if level == summary.WARNING else st.info)(text)
    tabs = st.tabs(list(TABS), key="tab", on_change="rerun")
    with tabs[0]:  # always drawn: the other tabs read its row selection
        orthologs_tab(result)
    with tabs[1]:
        if tabs[1].open:
            alignment_tab()
    with tabs[2]:
        if tabs[2].open:
            downloads_tab(result)
    with tabs[3]:
        if tabs[3].open:
            run_info_tab(result)


# ------------------------------------------------------------------------------ main


def main() -> None:
    load_env()
    st.set_page_config(page_title="wingman", page_icon=str(ASSETS / "logo-icon.svg"),
                       layout="wide")
    st.logo(str(ASSETS / "logo-lockup.svg"),
            icon_image=str(ASSETS / "logo-icon-transparent.svg"), size="large")
    # Assign every key on every run. Streamlit drops a widget's value when the widget
    # is not drawn (a closed tab) or is redrawn disabled (during a run); a value that
    # was assigned through session state survives both.
    for key, value in DEFAULTS.items():
        st.session_state[key] = st.session_state.get(key, value)
    keep_alignment_state()
    sidebar()
    state = st.session_state
    if state.running:
        execute_run()
    if state.error is not None:
        show_error(state.error)
    if state.result is not None:
        show_result(state.result)
    elif state.error is None:
        st.markdown(
            "Enter a *Drosophila melanogaster* gene in the sidebar and press **Run** to "
            "fetch its orthologs' coding sequences and view a codon-aware alignment.")


main()
