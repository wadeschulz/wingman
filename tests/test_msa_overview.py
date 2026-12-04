"""The MSAViewer overview page (Phase 5) and the vendored bundle."""

import hashlib
import json
import re
from dataclasses import replace
from pathlib import Path

import pytest

from test_align import from_protein, run
from wingman.align import align
from wingman.viewer import colors
from wingman.viewer.msa_overview import (
    MAX_ALIGNMENT_HEIGHT,
    overview_document,
    page_height,
    scheme_colours,
    sequences,
)

STATIC = Path(__file__).resolve().parents[1] / "app" / "static" / "msa"
URL = "/app/static/msa/msa.js"


def page_data(page):
    match = re.search(r'<script type="application/json" id="wm-msa-data">(.*?)</script>', page,
                      re.DOTALL)
    return json.loads(match.group(1))


def test_vendored_bundle_is_the_recorded_file():
    recorded = dict(re.findall(r"`(msa\.js|LICENSE)`\s*\|\s*`([0-9a-f]{64})`",
                               (STATIC / "README.md").read_text(encoding="utf-8")))
    assert set(recorded) == {"msa.js", "LICENSE"}
    for name, digest in recorded.items():
        assert hashlib.sha256((STATIC / name).read_bytes()).hexdigest() == digest
    assert "Boost Software License" in (STATIC / "LICENSE").read_text(encoding="utf-8")


@pytest.mark.parametrize("mode", ["msa", "pairwise"])
def test_same_rows_order_and_names_as_the_codon_view(mode):
    alignment = align(run("Cdk1").records, mode)
    data = page_data(overview_document(alignment, script_src=URL))
    assert [seq["name"] for seq in data["seqs"]] == [row.label for row in alignment.rows]
    assert [seq["seq"] for seq in data["seqs"]] == [row.protein_aligned
                                                    for row in alignment.rows]
    assert [seq["id"] for seq in data["seqs"]] == [str(i + 1)
                                                   for i in range(len(alignment.rows))]
    assert data["columns"] == alignment.n_columns
    assert {len(seq["seq"]) for seq in data["seqs"]} == {alignment.n_columns}
    assert sequences(alignment) == data["seqs"]


def test_page_loads_only_the_vendored_script():
    alignment = align(run("Cdk1").records, "msa")
    page = overview_document(alignment, script_src=URL)
    assert page.startswith("<!DOCTYPE html>")
    assert re.findall(r'<script src="([^"]*)"', page) == [URL]
    assert "http://" not in page and "https://" not in page
    inline = overview_document(alignment, script_text="var msa = 1;")
    assert "<script>var msa = 1;</script>" in inline and "src=" not in inline
    with pytest.raises(ValueError):
        overview_document(alignment)
    with pytest.raises(ValueError):
        overview_document(alignment, script_src=URL, script_text="x")


@pytest.mark.parametrize("scheme", colors.SCHEMES)
def test_colour_scheme_and_logo_options(scheme):
    alignment = align(run("Cdk1").records, "msa")
    data = page_data(overview_document(alignment, script_src=URL, scheme=scheme, logo=False))
    assert data["logo"] is False
    if scheme == "none":
        assert data["colours"] is None and scheme_colours(scheme) == {}
    else:
        assert data["colours"] == {aa: bg for aa, (bg, _) in
                                   colors.residue_colours(scheme).items()}
        assert len(data["colours"]) == 20


def test_names_cannot_break_out_of_the_data_script():
    nasty = '</script><script>alert("x")</script><!-- &  '
    a = from_protein("a", "MKTAYIAKQR", species="fly", role="query")
    b = from_protein("b", "MKTAYLAKQR", species="human")
    a = replace(a, mapping=replace(a.mapping, symbol=nasty))
    alignment = align([a, b], "msa")
    page = overview_document(alignment, script_src='x"><script>alert(1)</script>')
    assert page.count("<script") == 3 and page.count("</script>") == 3
    assert 'alert("x")' not in page and " " not in page
    assert page_data(page)["seqs"][0]["name"] == f"fly {nasty}"
    assert 'src="x&quot;&gt;&lt;script&gt;' in page


def test_page_height_grows_with_the_rows_up_to_a_limit():
    assert page_height(8) == 8 * 15 + 5 + 245 and page_height(8, logo=False) == 8 * 15 + 5 + 125
    assert page_height(27) < page_height(28) == page_height(500) == MAX_ALIGNMENT_HEIGHT + 245
    alignment = align(run("Cdk1").records, "msa")
    assert page_data(overview_document(alignment, script_src=URL))["height"] == 8 * 15 + 5


def test_page_has_a_slider_for_columns_and_one_for_rows():
    page = overview_document(align(run("Cdk1").records, "msa"), script_src=URL)
    for slider, attribute in (("wm-msa-scroll", "_alignmentScrollLeft"),
                              ("wm-msa-rows", "_alignmentScrollTop")):
        assert page.count(f'<input type="range" id="{slider}"') == 1
        assert f'bind("{slider}", "{attribute}"' in page
    assert "<label>Columns<input" in page and "<label>Rows<input" in page
