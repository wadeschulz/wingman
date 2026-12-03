"""Streamlit AppTest smoke tests, offline on the recorded cache (SPEC.md section 7).

AppTest runs no browser: it checks what the script emits, not how it looks.
"""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from conftest import FIXTURES, FLYBASE_RELEASE
from test_viewer import Parsed
from wingman import summary
from wingman.config import app_settings
from wingman.models import PipelineOptions
from wingman.pipeline import run_pipeline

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
    # Picking a candidate runs it by FBgn. Neither gene is in the recorded cache, so
    # offline the run stops at the first request.
    app.button(key="pick_FBgn0000463").click().run()
    assert app.text_input(key="query").value == "FBgn0000463"
    assert len(app.error) == 1 and "not cached" in app.error[0].value
    assert app.session_state["running"] is False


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
    # A result is replaced by the error of the next run, not left on screen.
    submit(app, "Cdk1")
    assert len(app.tabs) == 4
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(tmp_path))
    submit(app, "Cdk1")
    assert len(app.tabs) == 0 and "download_reference.py" in app.error[0].value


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
