"""Streamlit AppTest smoke tests, offline on the recorded cache (SPEC.md section 7).

AppTest runs no browser: it checks what the script emits, not how it looks.
"""

import json
import re
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from conftest import FIXTURES, FLYBASE_RELEASE
from orthology_file import write_orthology_file
from test_viewer import Parsed
from wingman import summary
from wingman.config import app_settings, pipeline_options
from wingman.models import PipelineOptions
from wingman.pipeline import run_pipeline
from wingman.species import BY_TOKEN

ROOT = Path(__file__).resolve().parents[1]
APP = str(ROOT / "app" / "streamlit_app.py")
CDK1_IDS = ["Dmel_FBtr0080051", "Hsap_ENST00000395284", "Mmus_ENSMUST00000020099",
            "Rnor_ENSRNOT00000086806", "Drer_ENSDART00000122407", "Xtro_ENSXETT00000120699",
            "Cele_T05G5.3.1", "Scer_YBR160W_mRNA"]


@pytest.fixture
def app(monkeypatch):
    monkeypatch.setenv("WINGMAN_CACHE_DIR", str(FIXTURES / "http"))
    monkeypatch.setenv("WINGMAN_OFFLINE", "1")
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(ROOT / "data"))
    monkeypatch.setenv("WINGMAN_FLYBASE_RELEASE", FLYBASE_RELEASE)
    return AppTest.from_file(APP, default_timeout=60).run()


def submit(app, query, **widgets):
    app.text_input(key="query").set_value(query)
    for key, value in widgets.items():
        app.get_by_key(key).set_value(value)
    app.button(key="run").click().run()
    assert not app.exception, app.exception
    return app


def open_tab(app, name):
    app.session_state["tab"] = name
    app.run()
    assert not app.exception, app.exception
    return app


def view(app):
    (html,) = app.get("html")
    return Parsed(html.proto.body)


def texts(elements):
    return [element.value for element in elements]


# ------------------------------------------------------------------------- the runs


def test_start_page(app):
    assert not app.exception
    assert "press **Run**" in app.markdown[0].value
    assert len(app.tabs) == 0 and app.session_state["result"] is None
    assert app.sidebar.caption[0].value == "Offline: only cached responses are used."
    assert [expander.label for expander in app.sidebar.expander] == ["Advanced", "About"]
    assert 'key="advanced"' in Path(APP).read_text(encoding="utf-8")  # keeps it open or closed
    assert summary.ABOUT in texts(app.sidebar.markdown)
    app.button(key="run").click().run()
    assert texts(app.info) == ["Enter a gene symbol, annotation ID, or FBgn."]
    assert app.session_state["running"] is False


def test_cdk1_from_query_to_rendered_alignment(app):
    submit(app, "Cdk1")
    assert app.subheader[0].value == "Cdk1 (FBgn0004106)"
    assert "7 ortholog rows, 8 sequences with a CDS, 0 failed, 0 skipped." in texts(app.caption)
    assert [tab.label for tab in app.tabs] == ["Orthologs", "Alignment", "Downloads",
                                               "Run info"]
    assert not app.warning and not app.error and not app.info
    table = app.dataframe[0].value
    assert list(table["seq_id"]) == CDK1_IDS and list(table.columns[:3]) == [
        "species", "symbol", "status"]
    assert list(app.session_state["selected"]) == CDK1_IDS  # every row with a CDS
    assert not app.get("html")  # the alignment tab is not drawn until it is opened
    assert app.session_state["running"] is False
    assert not app.text_input(key="query").disabled
    assert app.text_input(key="query").value == "Cdk1"  # the form keeps its values

    open_tab(app, "Alignment")
    parsed = view(app)
    assert parsed.view["data-layout"] == "scroll" and parsed.blocks == [(1, 336)]
    assert [row["seq"] for row in parsed.rows if row["kind"] == "seq"] == CDK1_IDS
    assert "wm-ref" in parsed.rows[1]["classes"]
    result = app.session_state["result"]
    for record in result.records:
        assert parsed.sequence(record.seq_id, "nt").replace("-", "") == "".join(
            record.analysis.codons)
    assert any("8 sequences, 336 codon columns. FAMSA" in c for c in texts(app.caption))


def test_display_controls_change_the_view_only(app):
    submit(app, "Cdk1")
    open_tab(app, "Alignment")
    result = app.session_state["result"]
    app.selectbox(key="layout").set_value("wrapped")
    app.selectbox(key="compare").set_value("differences")
    app.selectbox(key="scheme").set_value("colorblind")
    app.toggle(key="highlight").set_value(True).run()
    assert not app.exception
    parsed = view(app)
    assert parsed.view["data-layout"] == "wrapped" and len(parsed.blocks) == 12
    assert "..." in parsed.sequence(CDK1_IDS[1], "nt")
    assert parsed.sequence(CDK1_IDS[0], "nt") == "".join(
        c for c in parsed.sequence(CDK1_IDS[0], "nt"))  # reference row in full
    assert "." not in parsed.sequence(CDK1_IDS[0], "aa")
    assert any("wm-h" in cell["classes"] for cell in parsed.cells(CDK1_IDS[0]))
    assert app.session_state["result"] is result  # the pipeline did not run again

    app.selectbox(key="layout").set_value("windowed").run()
    app.number_input(key="window_start").set_value(101)
    app.number_input(key="window_width").set_value(40).run()
    assert view(app).blocks == [(101, 140)]
    app.selectbox(key="rows_shown").set_value("aa").run()
    assert all(cell["nt"] is None for cell in view(app).cells(CDK1_IDS[0]))


def test_pairwise_mode_and_pair_selection(app):
    submit(app, "Cdk1")
    open_tab(app, "Alignment")
    app.segmented_control(key="mode").set_value("pairwise").run()
    assert not app.exception
    parsed = view(app)
    assert [row["seq"] for row in parsed.rows if row["kind"] == "seq"] == CDK1_IDS[:2]
    metrics = {metric.label: metric.value for metric in app.metric}
    assert metrics["Identity"] == "71.7%" and metrics["Gaps"] == "0"
    assert metrics["Score"] == "1155"

    app.selectbox(key="pair_b").set_value("Scer_YBR160W_mRNA").run()
    assert [row["seq"] for row in view(app).rows if row["kind"] == "seq"] == [
        CDK1_IDS[0], "Scer_YBR160W_mRNA"]
    app.selectbox(key="pair_a").set_value("Scer_YBR160W_mRNA").run()
    rows = [row for row in view(app).rows if row["kind"] == "seq"]
    assert rows[0]["seq"] == "Scer_YBR160W_mRNA" and "wm-ref" in rows[0]["classes"]
    assert rows[1]["seq"] != rows[0]["seq"]

    # The mode, the pair and the display settings outlive a visit to another tab,
    # so the downloads are of the alignment that was on screen.
    app.selectbox(key="scheme").set_value("none").run()
    pair = (app.session_state["pair_a"], app.session_state["pair_b"])
    open_tab(app, "Downloads")
    assert app.session_state["mode"] == "pairwise" and app.session_state["scheme"] == "none"
    assert (app.session_state["pair_a"], app.session_state["pair_b"]) == pair
    assert len(app.download_button) == 6
    open_tab(app, "Alignment")
    assert [row["seq"] for row in view(app).rows if row["kind"] == "seq"] == list(pair)


def test_row_selection_drives_the_alignment(monkeypatch, app):
    submit(app, "Cdk1")
    key = f"rows_{app.session_state['run_id']}"
    app.session_state[key] = {"selection": {"rows": [0, 1, 7]}}
    open_tab(app, "Alignment")
    assert list(app.session_state["selected"]) == [CDK1_IDS[0], CDK1_IDS[1], CDK1_IDS[7]]
    parsed = view(app)
    assert [row["seq"] for row in parsed.rows if row["kind"] == "seq"] == [
        CDK1_IDS[0], CDK1_IDS[1], CDK1_IDS[7]]
    assert parsed.blocks[0][1] < 336  # realigned without the worm N-terminal extension

    app.session_state[key] = {"selection": {"rows": [3]}}
    app.run()
    assert not app.get("html")
    assert "Select at least two sequences on the Orthologs tab to align them." in texts(
        app.info)
    open_tab(app, "Downloads")
    assert [button.key for button in app.download_button] == ["dl_fasta", "dl_manifest",
                                                              "dl_log"]


def test_downloads_and_run_info(app):
    submit(app, "Cdk1")
    open_tab(app, "Downloads")
    assert [button.key for button in app.download_button] == [
        "dl_fasta", "dl_manifest", "dl_log", "dl_protein", "dl_codon", "dl_html"]
    assert not app.get("html")
    open_tab(app, "Run info")
    tables = [table.value for table in app.table]
    assert list(tables[0]["Version"])[1:5] == ["9.2.0", "116", "63", FLYBASE_RELEASE]
    assert "stringency" in list(tables[1]["Parameter"])
    assert "No sequence has a QC flag." in texts(app.caption)
    assert "alliance" in app.code[0].value.lower()


def test_ambiguous_query_offers_the_candidates(app):
    submit(app, "Dl")
    assert app.session_state["result"] is None and len(app.tabs) == 0
    assert texts(app.warning) == [("That name fits more than one gene. Choose the one you "
                                  "mean.")]
    picks = {button.key: button.label for button in app.button if button.key != "run"}
    assert picks == {"pick_FBgn0000463": "Delta (FBgn0000463)",
                     "pick_FBgn0260632": "dl (FBgn0260632)"}
    # Picking a candidate runs it by FBgn and leaves the typed text in the box. Neither
    # gene is in the recorded cache, so offline the run stops at the first request.
    app.button(key="pick_FBgn0000463").click().run()
    assert app.text_input(key="query").value == "Dl"
    assert len(app.error) == 1 and "FBgn0000463" in app.error[0].value
    assert "not cached" in app.error[0].value
    assert app.session_state["running"] is False
    assert "Dl \u2192 Delta (FBgn0000463)" in texts(app.sidebar.caption)
    # A plain Run of the same text runs the chosen gene again instead of asking again.
    app.button(key="run").click().run()
    assert not app.warning and "FBgn0000463" in app.error[0].value
    # "Choose another gene" offers the candidates again without a request.
    app.button(key="choose_again").click().run()
    assert app.session_state["choice"] is None and len(app.warning) == 1
    assert {b.key for b in app.button} == {"run", "pick_FBgn0000463", "pick_FBgn0260632"}
    # The pick is for the text that was ambiguous, even if the box was edited since.
    app.text_input(key="query").set_value("something else")
    app.button(key="pick_FBgn0260632").click().run()
    assert app.text_input(key="query").value == "Dl"
    assert "FBgn0260632" in app.error[0].value
    # Other text forgets the choice.
    submit(app, "Cdk1")
    assert app.session_state["choice"] is None and app.session_state["shown_as"] is None
    assert "choose_again" not in {b.key for b in app.button}


def test_picked_candidate_is_shown_with_the_result(monkeypatch, app):
    """The pipeline is stubbed: no ambiguous gene is in the recorded cache."""
    cdk1 = offline("Cdk1")
    import wingman.pipeline as pipeline_module
    real = pipeline_module.run_pipeline
    asked = []

    def fake(query, options=None, progress=None):
        asked.append(query)
        if query == "Dl":
            return real(query, options, progress)  # ambiguous, from the FlyBase tables
        return cdk1

    monkeypatch.setattr(pipeline_module, "run_pipeline", fake)
    submit(app, "Dl")
    app.button(key="pick_FBgn0000463").click().run()
    assert not app.exception
    assert asked == ["Dl", "FBgn0000463"]
    assert app.text_input(key="query").value == "Dl"
    assert "Query: Dl \u2192 Cdk1 (FBgn0004106)" in texts(app.caption)
    assert len(app.tabs) == 4
    app.button(key="run").click().run()
    assert asked[-1] == "FBgn0000463" and len(app.tabs) == 4


def test_zero_ortholog_query(app):
    submit(app, "rpr")
    assert app.subheader[0].value == "rpr (FBgn0011706)"
    assert "No orthologs were found for rpr at the stringent filter." in texts(app.info)
    assert "Select at least two sequences to align them." in texts(app.info)
    assert list(app.dataframe[0].value["symbol"]) == ["rpr"]
    open_tab(app, "Alignment")
    assert not app.get("html") and not app.exception
    open_tab(app, "Downloads")
    assert len(app.download_button) == 3


def test_unresolved_and_missing_reference(monkeypatch, app, tmp_path):
    submit(app, "no_such_gene_xyz")
    assert len(app.error) == 1 and app.session_state["result"] is None
    # Offline, an unknown symbol is a cache miss: the message says what to do about it.
    assert "offline" in app.error[0].value and "not in the cache" in app.error[0].value
    # A result is replaced by the error of the next run, not left on screen.
    submit(app, "Cdk1")
    assert len(app.tabs) == 4
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(tmp_path))
    submit(app, "Cdk1")
    assert len(app.tabs) == 0 and "download_reference.py" in app.error[0].value


def test_advanced_options(monkeypatch, app, flybase_dir):
    assert app.sidebar.expander[0].label == "Advanced"
    assert app.checkbox(key="refresh").disabled  # the fixture app is offline
    submit(app, "Cdk1", no_reference=True)
    parameters = app.session_state["result"].metadata.parameters
    assert (parameters["reference"], parameters["refresh"],
            parameters["orthology_source"]) == ("N", "N", "api")
    assert list(app.dataframe[0].value["seq_id"]) == CDK1_IDS[1:]
    assert not app.warning  # leaving the reference out is not a failed reference
    assert app.checkbox(key="no_reference").value is True  # the form keeps its values

    # The bulk file: absent from the reference directory, then present (synthetic).
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(flybase_dir))
    monkeypatch.delenv("WINGMAN_FLYBASE_RELEASE")
    submit(app, "Cdk1", orthologs_file=True, no_reference=False)
    assert len(app.tabs) == 0 and len(app.error) == 1
    assert "download_reference.py --orthology" in app.error[0].value
    write_orthology_file(flybase_dir)
    submit(app, "Cdk1")
    source = app.session_state["result"].metadata.parameters["orthology_source"]
    assert source.startswith("file ORTHOLOGY-ALLIANCE_COMBINED_99.tsv.gz")
    ids = list(app.dataframe[0].value["seq_id"])  # the same genes, in the file's order
    assert ids[0] == CDK1_IDS[0] and sorted(ids) == sorted(CDK1_IDS)
    # The file is stringent only: choosing "all" turns the option off and disables it.
    app.radio(key="stringency").set_value("all").run()
    assert app.checkbox(key="orthologs_file").value is False
    assert app.checkbox(key="orthologs_file").disabled


def test_refresh_is_for_one_run(monkeypatch, app):
    monkeypatch.delenv("WINGMAN_OFFLINE")
    import wingman.pipeline as pipeline_module
    cdk1 = offline("Cdk1")
    seen = []
    monkeypatch.setattr(pipeline_module, "run_pipeline",
                        lambda query, options=None, progress=None: seen.append(options) or cdk1)
    app.run()
    assert not app.checkbox(key="refresh").disabled and not app.sidebar.caption
    submit(app, "Cdk1", refresh=True)
    assert seen[-1].refresh is True and seen[-1].offline is False
    assert app.checkbox(key="refresh").value is False
    submit(app, "Cdk1")
    assert seen[-1].refresh is False and len(app.tabs) == 4


def test_sidebar_options_reach_the_pipeline(app):
    submit(app, "tin", species=["human", "yeast"], stringency="all", best_only=True)
    parameters = app.session_state["result"].metadata.parameters
    assert (parameters["species"], parameters["stringency"], parameters["best_only"]) == (
        "human,yeast", "all", "Y")
    assert set(app.dataframe[0].value["species"]) <= {"fly", "human", "yeast"}
    app.multiselect(key="species").set_value([])
    app.button(key="run").click().run()
    assert texts(app.info)[0] == "Choose at least one species."


# ------------------------------------------------------------------ package helpers


def offline(query, **kw):
    return run_pipeline(query, PipelineOptions(
        reference_dir=ROOT / "data", flybase_release=FLYBASE_RELEASE,
        cache_dir=FIXTURES / "http", offline=True, **kw))


def test_summary_helpers():
    result = offline("tin")
    frame = summary.manifest_frame(result)
    assert len(frame) == len(result.rows) == 13
    assert set(frame.columns) == set(result.rows[0].values) and frame.columns[0] == "species"
    assert frame["cds_length"].iloc[0] == len(result.records[0].cds)
    assert summary.default_selection(result) == list(range(13))
    chosen = summary.selected_records(result, [5, 0, 99, 5])
    assert [r.seq_id for r in chosen] == [result.rows[0]["seq_id"], result.rows[5]["seq_id"]]
    assert summary.notices(result) == [("info", "No ortholog in: yeast.")]
    assert summary.counts(result) == {"orthologs": 12, "with_cds": 13, "failed": 0,
                                      "skipped": 0}
    assert summary.qc_summary(result.records).empty

    no_reference = offline("Cdk1", reference=False)
    assert summary.notices(no_reference) == []
    assert summary.default_selection(offline("rpr", reference=False)) == []

    wide = offline("tin", stringency="all")
    levels = dict(summary.notices(wide))
    assert set(levels) <= {"warning", "info"}
    have = {r.seq_id for r in wide.records}
    assert summary.default_selection(wide) == [
        i for i, row in enumerate(wide.rows) if row["seq_id"] in have]


def test_app_settings_from_the_environment(monkeypatch, tmp_path):
    for name in ("WINGMAN_OFFLINE", "WINGMAN_REFERENCE_DIR", "WINGMAN_FLYBASE_RELEASE"):
        monkeypatch.delenv(name, raising=False)
    assert app_settings() == app_settings().__class__()
    monkeypatch.setenv("WINGMAN_OFFLINE", "Yes")
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(tmp_path))
    monkeypatch.setenv("WINGMAN_FLYBASE_RELEASE", " fb_2026_03 ")
    settings = app_settings()
    assert (settings.offline, settings.reference_dir, settings.flybase_release) == (
        True, tmp_path, "fb_2026_03")
    monkeypatch.setenv("WINGMAN_OFFLINE", "0")
    assert app_settings().offline is False


def test_pipeline_options_from_the_form(tmp_path):
    settings = app_settings().__class__(offline=False, reference_dir=tmp_path,
                                        flybase_release="fb_2026_03")
    plain = pipeline_options(settings, species=["human", "yeast"])
    assert plain == PipelineOptions(
        species=(BY_TOKEN["human"], BY_TOKEN["yeast"]), reference_dir=tmp_path,
        flybase_release="fb_2026_03")
    full = pipeline_options(settings, species=["worm"], stringency="all", best_only=True,
                            all_transcripts=True, refresh=True, orthologs_file=True,
                            reference=False)
    assert (full.stringency, full.best_only, full.all_transcripts, full.refresh,
            full.orthology_source, full.reference, full.offline) == (
        "all", True, True, True, "file", False, False)
    offline_settings = app_settings().__class__(offline=True)
    refused = pipeline_options(offline_settings, species=["human"], refresh=True)
    assert (refused.offline, refused.refresh, refused.reference_dir) == (True, False, None)


def test_choice_helpers():
    choice = {"typed": "Dl", "fbgn": "FBgn0000463", "symbol": "Delta", "candidates": []}
    assert summary.query_to_run("Dl", choice) == "FBgn0000463"
    assert summary.query_to_run("dl", choice) == "dl"  # case-sensitive, like the resolver
    assert summary.query_to_run("Dl", None) == "Dl"
    assert summary.choice_applies(choice, "Dl") and not summary.choice_applies(None, "Dl")
    assert summary.choice_label("Dl", "Delta", "FBgn0000463") == "Dl \u2192 Delta (FBgn0000463)"


# ------------------------------------------------------------- optional sub-views


def test_overview_view_has_the_codon_view_rows(app):
    submit(app, "Cdk1")
    open_tab(app, "Alignment")
    app.segmented_control(key="view").set_value("overview").run()
    assert not app.exception and not app.get("html")
    (frame,) = app.get("iframe")
    page = frame.proto.srcdoc
    data = json.loads(re.search(r'id="wm-msa-data">(.*?)</script>', page, re.DOTALL).group(1))
    assert [seq["name"] for seq in data["seqs"]][:3] == ["fly Cdk1", "human CDK1",
                                                         "mouse Cdk1"]
    assert len(data["seqs"]) == 8 and data["columns"] == 336
    assert '<script src="/app/static/msa/msa.js">' in page
    # Pairwise: the two rows of the pair, and the scheme chosen for the codon view.
    app.segmented_control(key="mode").set_value("pairwise").run()
    app.selectbox(key="scheme").set_value("none").run()
    data = json.loads(re.search(r'id="wm-msa-data">(.*?)</script>',
                                app.get("iframe")[0].proto.srcdoc, re.DOTALL).group(1))
    assert [seq["name"] for seq in data["seqs"]] == ["fly Cdk1", "human CDK1"]
    assert data["colours"] is None
    # Settings made in one view outlive a visit to another view.
    app.toggle(key="overview_logo").set_value(False).run()
    app.segmented_control(key="view").set_value("codon").run()
    app.selectbox(key="layout").set_value("wrapped").run()
    app.segmented_control(key="view").set_value("tree").run()
    app.segmented_control(key="view").set_value("overview").run()
    assert app.session_state["overview_logo"] is False
    assert app.session_state["layout"] == "wrapped" and app.session_state["scheme"] == "none"
    # The view survives a visit to another tab.
    open_tab(app, "Run info")
    open_tab(app, "Alignment")
    assert app.session_state["view"] == "overview" and len(app.get("iframe")) == 1


def test_single_sequence_view(app):
    submit(app, "Cdk1")
    open_tab(app, "Alignment")
    app.segmented_control(key="view").set_value("sequence").run()
    assert not app.exception
    result = app.session_state["result"]
    assert app.selectbox(key="sequence_id").value == CDK1_IDS[0]
    assert app.code[-1].value == result.records[0].analysis.protein_display
    app.selectbox(key="sequence_id").set_value(CDK1_IDS[7]).run()
    assert not app.exception
    assert app.code[-1].value == result.records[7].analysis.protein_display
    assert any("Translation" in m.value for m in app.markdown)


def test_sequence_view_data():
    cdk1 = offline("Cdk1").records[0]
    view = summary.sequence_view(cdk1)
    assert view["seq"] == cdk1.cds and view["name"] == "fly Cdk1" and view["note"] is None
    assert view["translations"] == [{"start": 0, "end": 891, "direction": 1}]
    assert view["protein"] == cdk1.analysis.protein_display
    mito = summary.sequence_view(offline("mt:CoI").records[1])
    assert mito["translations"] == [] and "genetic code 2" in mito["note"]


def test_tree_view_and_order_rows_by_tree(app):
    submit(app, "Cdk1")
    open_tab(app, "Alignment")
    app.segmented_control(key="view").set_value("tree").run()
    assert not app.exception
    assert not app.get("html")  # st.html would strip the SVG; the tree is in an iframe
    (frame,) = app.get("iframe")
    body = frame.proto.srcdoc
    assert "<svg" in body and body.count('class="wm-tree-leaf') == 8 and "<script" not in body
    assert any("not a phylogeny" in c for c in texts(app.caption))

    app.toggle(key="tree_order").set_value(True).run()
    app.segmented_control(key="view").set_value("codon").run()
    order = [row["seq"] for row in view(app).rows if row["kind"] == "seq"]
    assert order[0] == CDK1_IDS[0] and sorted(order) == sorted(CDK1_IDS) and order != CDK1_IDS
    # Mouse and rat are neighbours in the tree, so adjacent in the reordered rows.
    assert abs(order.index(CDK1_IDS[2]) - order.index(CDK1_IDS[3])) == 1
    app.segmented_control(key="view").set_value("overview").run()
    names = [seq["name"] for seq in json.loads(re.search(
        r'id="wm-msa-data">(.*?)</script>', app.get("iframe")[0].proto.srcdoc, re.DOTALL).group(1))["seqs"]]
    result = app.session_state["result"]
    by_id = {r.seq_id: f"{r.species.token} {r.mapping.symbol}" for r in result.records}
    assert names == [by_id[seq_id] for seq_id in order]

    # No tree in pairwise mode or below three rows; the row order falls back.
    app.segmented_control(key="view").set_value("tree").run()
    app.segmented_control(key="mode").set_value("pairwise").run()
    assert not app.get("iframe")
    assert "The tree needs a multiple alignment of at least three sequences." in texts(app.info)
    app.segmented_control(key="view").set_value("codon").run()
    assert [row["seq"] for row in view(app).rows if row["kind"] == "seq"] == CDK1_IDS[:2]


# --------------------------------------------------------- error states, large data


def test_unexpected_error_is_reported_and_the_form_stays_usable(monkeypatch, app, capsys):
    import wingman.pipeline as pipeline_module
    real = pipeline_module.run_pipeline

    def boom(query, options=None, progress=None):
        raise RuntimeError("surprise")

    monkeypatch.setattr(pipeline_module, "run_pipeline", boom)
    submit(app, "Cdk1")  # no exception reaches Streamlit
    (error,) = app.error
    assert "unexpected error: Cdk1: RuntimeError: surprise" in error.value
    assert "Traceback" in capsys.readouterr().err  # the details go to the terminal
    assert app.session_state["running"] is False and app.session_state["pending"] is None
    assert not app.button(key="run").disabled and not app.text_input(key="query").disabled
    monkeypatch.setattr(pipeline_module, "run_pipeline", real)
    submit(app, "Cdk1")
    assert not app.error and len(app.tabs) == 4


@pytest.mark.parametrize("error, text", [
    ("HttpError", "The run did not finish: Cdk1: GET https://x: HTTP 503 after 4 attempts. If "),
    ("CacheError", "cannot open the HTTP cache"),
    ("ReferenceError", "cannot be read"),
])
def test_request_and_setup_failures_have_their_own_messages(monkeypatch, app, error, text):
    import wingman.pipeline as pipeline_module
    from wingman.http import CacheError, HttpError
    from wingman.reference import ReferenceError as WingmanReferenceError

    raised = {"HttpError": HttpError("GET https://x: HTTP 503 after 4 attempts"),
              "CacheError": CacheError("cannot open the HTTP cache /x: denied"),
              "ReferenceError": WingmanReferenceError("fb.tsv.gz in /x cannot be read")}[error]

    def fail(query, options=None, progress=None):
        raise raised

    monkeypatch.setattr(pipeline_module, "run_pipeline", fail)
    submit(app, "Cdk1")
    (shown,) = app.error
    assert text in shown.value and "bug" not in shown.value
    assert app.session_state["running"] is False and not app.button(key="run").disabled


def test_selection_with_fewer_than_two_alignable_sequences(app):
    submit(app, "Cdk1", all_transcripts=True)
    result = app.session_state["result"]
    duplicate = next(r for r in result.records if r.duplicate_of)
    positions = [i for i, row in enumerate(result.rows)
                 if row["seq_id"] in (duplicate.seq_id, duplicate.duplicate_of)]
    assert len(positions) == 2
    app.session_state[f"rows_{app.session_state['run_id']}"] = {"selection": {"rows": positions}}
    open_tab(app, "Alignment")
    assert not app.get("html") and not app.get("iframe")
    assert any("Fewer than two of the selected sequences can be aligned" in text
               for text in texts(app.info))
    assert any(duplicate.seq_id in text and "identical to" in text
               for text in texts(app.caption))
    for name in ("overview", "sequence", "tree"):  # the other views get no further either
        app.session_state["view"] = name
        app.run()
        assert not app.exception and not app.get("iframe")
    open_tab(app, "Downloads")
    assert [button.key for button in app.download_button] == ["dl_fasta", "dl_manifest",
                                                              "dl_log"]


def test_alignment_too_large_to_draw_whole(monkeypatch, app):
    """The limits are lowered so that Cdk1 (8 x 336 = 2,688 codon cells) is over them."""
    import importlib

    import wingman.align.tree as tree_module

    # Not "import wingman.viewer.render": the package exports a function of that name.
    render_module = importlib.import_module("wingman.viewer.render")
    monkeypatch.setattr(render_module, "MAX_FULL_CELLS", 1000)
    monkeypatch.setattr(tree_module, "MAX_ROWS", 7)
    submit(app, "Cdk1")
    app.session_state["layout"] = "scroll"
    open_tab(app, "Alignment")
    parsed = view(app)
    assert parsed.view["data-layout"] == "windowed" and parsed.blocks == [(1, 125)]
    notes = texts(app.info)
    assert any("2,688 codon cells (8 sequences by 336 columns), more than the 1,000 that the "
               "scroll layout can draw at once" in note for note in notes)
    assert any("the window is limited to 125 columns" in note for note in notes)
    # The window can still be moved and narrowed; a narrower one needs no note.
    app.number_input(key="window_start").set_value(301).run()
    app.number_input(key="window_width").set_value(20).run()
    assert view(app).blocks == [(301, 320)]
    assert not any("the window is limited" in note for note in texts(app.info))

    app.segmented_control(key="view").set_value("tree").run()
    assert not app.get("iframe")
    assert any("limited to 7 sequences; this alignment has 8" in note
               for note in texts(app.info))
    app.session_state["tree_order"] = True  # ignored while no tree is offered
    app.segmented_control(key="view").set_value("codon").run()
    assert [row["seq"] for row in view(app).rows if row["kind"] == "seq"] == CDK1_IDS

    open_tab(app, "Downloads")
    assert any("2,688 codon cells" in text and "MB" in text for text in texts(app.caption))
    assert "dl_html" in [button.key for button in app.download_button]
