"""The codon viewer: structure, round trip through the HTML, controls, and --html."""

import re
from dataclasses import replace
from html import escape
from html.parser import HTMLParser

import pytest

from test_align import from_protein, gpx1, make_record, run
from test_cli import run as run_cli
from wingman import cli
from wingman.align import align
from wingman.viewer import RenderOptions, colors, render, render_document
from wingman.viewer.flags import html_options
from wingman.viewer.render import (
    MAX_FULL_CELLS,
    MAX_SCROLL_CELLS,
    MIN_WINDOW_WIDTH,
    PRINT_CLIPPED,
    block_lines,
    block_width,
    cell_count,
    choose_layout,
    column_ranges,
    fit_options,
    html_megabytes,
)
from wingman.writers import write_alignment_html

LAYOUTS = ("scroll", "wrapped", "windowed")


class Parsed(HTMLParser):
    """Rows and cells of a rendered alignment.

    ``rows`` is a list of dicts, one per ``div.wm-row`` in document order:
    ``kind`` (seq, ruler, cons, ident), ``seq`` (data-seq), ``classes``, ``name``,
    ``badge`` (its title, or None), ``block`` (index) and ``cells``. A cell is a ``<b>``
    directly inside the row: a dict with ``classes``, ``title``, ``nt`` (the cell's own
    text in a sequence row), ``aa`` (the text of its ``<i>``), ``aa_classes`` and ``text``
    (the cell's own text in any other row). ``nt`` and ``aa`` are None when that line is
    absent.
    """

    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.rows, self.blocks, self.tags, self.scripts = [], [], [], 0
        self.view = None
        self.stack = []  # (tag, role) of the open elements
        self.feed(text)
        self.close()

    def roles(self):
        return [role for _, role in self.stack]

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        classes = set((attrs.get("class") or "").split())
        self.tags.append((tag, attrs))
        self.scripts += tag == "script"
        parent = self.stack[-1][1] if self.stack else None
        role = None
        if "wm-view" in classes:
            self.view = attrs
        elif "wm-block" in classes:
            self.blocks.append((int(attrs["data-start"]), int(attrs["data-end"])))
        elif "wm-row" in classes:
            role = "row"
            kind = next(k for k in ("seq", "ruler", "cons", "ident") if f"wm-{k}" in classes)
            self.rows.append({"kind": kind, "seq": attrs.get("data-seq"), "classes": classes,
                              "name": "", "name_title": None, "badge": None,
                              "block": len(self.blocks) - 1, "cells": []})
        elif "wm-name" in classes:
            role = "name"
            self.rows[-1]["name_title"] = attrs.get("title")
        elif "wm-badge" in classes:
            role = "badge"
            self.rows[-1]["badge"] = attrs.get("title")
        elif tag == "b" and parent == "row":
            role = "cell"
            self.rows[-1]["cells"].append({"classes": classes, "title": attrs.get("title"),
                                           "nt": None, "aa": None, "aa_classes": set(),
                                           "text": ""})
        elif tag == "i" and parent == "cell":
            role = "aa"
            self.rows[-1]["cells"][-1]["aa"] = ""
            self.rows[-1]["cells"][-1]["aa_classes"] = classes
        self.stack.append((tag, role))

    def handle_endtag(self, tag):
        while self.stack and self.stack.pop()[0] != tag:
            pass

    def handle_data(self, data):
        roles = self.roles()
        if "badge" in roles:
            return
        if "name" in roles:
            self.rows[-1]["name"] += data
        elif "aa" in roles:
            self.rows[-1]["cells"][-1]["aa"] += data
        elif "cell" in roles:  # the cell's own text, or a coloured base inside it
            cell = self.rows[-1]["cells"][-1]
            if self.rows[-1]["kind"] == "seq":
                cell["nt"] = (cell["nt"] or "") + data
            else:
                cell["text"] += data

    def sequence(self, seq_id, line):
        """One row's cells joined across blocks: ``line`` is "nt" or "aa"."""
        return "".join(cell[line] for row in self.rows if row["seq"] == seq_id
                       for cell in row["cells"])

    def cells(self, seq_id):
        return [cell for row in self.rows if row["seq"] == seq_id for cell in row["cells"]]


@pytest.fixture(scope="module")
def cdk1():
    return align(run("Cdk1").records, "msa")


# ------------------------------------------------------------------------- structure


@pytest.mark.parametrize("layout", LAYOUTS)
@pytest.mark.parametrize("query, mode", [("Cdk1", "msa"), ("mt:CoI", "msa"), ("tin", "msa"),
                                         ("Cdk1", "pairwise")])
def test_round_trip_through_the_html(layout, query, mode):
    alignment = align(run(query).records, mode)
    options = RenderOptions(layout=layout, window_start=1, window_width=alignment.n_columns)
    parsed = Parsed(render(alignment, options))
    assert parsed.view["data-layout"] == layout and parsed.scripts == 0
    # The layout class must not be the scroll container's class.
    assert parsed.view["class"].split() == ["wm-view", f"wm-layout-{layout}"]
    for row in alignment.rows:
        assert parsed.sequence(row.seq_id, "nt") == row.codons_aligned
        assert parsed.sequence(row.seq_id, "aa") == row.protein_aligned
    # Blocks tile the alignment, and every row of a block has one cell per column.
    spans = [range(start - 1, end) for start, end in parsed.blocks]
    assert spans == column_ranges(alignment, options)
    assert [i for span in spans for i in span] == list(range(alignment.n_columns))
    for row in parsed.rows:
        assert len(row["cells"]) == len(spans[row["block"]])
    if layout == "wrapped":
        assert all(len(span) == 30 for span in spans[:-1]) and len(spans) > 1
    else:
        assert len(spans) == 1


def test_block_structure_and_names(cdk1):
    parsed = Parsed(render(cdk1, RenderOptions(layout="wrapped")))
    first = [row for row in parsed.rows if row["block"] == 0]
    assert [row["kind"] for row in first] == ["ruler"] + ["seq"] * 8 + ["cons", "ident"]
    assert [row["seq"] for row in first[1:9]] == [row.seq_id for row in cdk1.rows]
    assert [row["name"] for row in first[1:4]] == ["fly Cdk1", "human CDK1", "mouse Cdk1"]
    assert "wm-ref" in first[1]["classes"]
    assert not any("wm-ref" in row["classes"] for row in first[2:])
    assert "Dmel_FBtr0080051" in first[1]["name_title"] and "FB:FBgn0004106" in \
        first[1]["name_title"]
    # Ruler: a label at column 1 and at every tenth column.
    ticks = [cell["text"] for row in parsed.rows if row["kind"] == "ruler"
             for cell in row["cells"]]
    assert [(i + 1, t) for i, t in enumerate(ticks) if t] == [
        (n, str(n)) for n in [1, *range(10, cdk1.n_columns + 1, 10)]]
    # Consensus row and identity bar follow the column statistics.
    consensus = "".join(cell["aa"] for row in parsed.rows if row["kind"] == "cons"
                        for cell in row["cells"])
    assert consensus == cdk1.columns.consensus
    bars = [cell for row in parsed.rows if row["kind"] == "ident" for cell in row["cells"]]
    assert len(bars) == cdk1.n_columns
    full = cdk1.columns.identity.index(1.0)
    assert f"column {full + 1} | identity 100% | occupancy 100%" == bars[full]["title"]


def test_codon_tooltips(cdk1):
    parsed = Parsed(render(cdk1))
    human = cdk1.rows[1]
    cells = parsed.cells(human.seq_id)
    column = next(i for i, cell in enumerate(human.cells) if cell.pos == 1)
    assert cells[column]["title"] == (
        f"human CDK1 | HGNC:1722 | ENST00000395284 | Met (M) | ATG | column {column + 1} "
        "| codon 1")
    assert cells[0]["title"] == "gap | column 1"  # the row's name says whose gap it is
    for cell, model in zip(cells, human.cells, strict=True):
        if not model.is_gap:
            assert f"| {model.codon} |" in cell["title"]
            assert cell["title"].endswith(f"codon {model.pos}")


def test_output_is_self_contained_and_prefixed(cdk1):
    text = render(cdk1, RenderOptions(nucleotide_colours=True, identity_threshold=0.8,
                                      compare="differences"))
    parsed = Parsed(text)
    assert text.startswith("<style>") and parsed.scripts == 0
    assert {tag for tag, _ in parsed.tags} <= {"style", "div", "span", "p", "b", "i", "u"}
    for _, attrs in parsed.tags:
        assert set(attrs) <= {"class", "title", "data-seq", "data-start", "data-end",
                              "data-layout"}
        assert all(name.startswith("wm-") for name in (attrs.get("class") or "").split())
    css = text[len("<style>"):text.index("</style>")]
    selectors = re.findall(r"(?:^|\})([^{}]+)\{", css)
    assert selectors
    for selector in selectors:
        for part in selector.split(","):  # every rule is scoped by a wm- class
            assert part.strip().startswith(".wm-"), selector
    assert "font-family:ui-monospace" in css and "monospace" in css
    assert f"color:{colors.PANEL_TEXT};background:{colors.PANEL_BACKGROUND}" in css
    assert "position:sticky" in css and "overflow-x:auto" in css and "width:3ch" in css
    assert "http" not in text and "url(" not in text


def test_everything_interpolated_is_escaped():
    nasty = '<script>alert("x")</script>&'
    a = from_protein("a", "MKTAYIAKQR", species="fly", role="query")
    b = from_protein("b", "MKTAYLAKQR", species="human")
    a = replace(a, seq_id='fly"<a', mapping=replace(a.mapping, symbol=nasty, gene_curie=nasty))
    b = replace(b, choice=replace(b.choice, transcript_id=nasty))
    alignment = replace(align([a, b], "msa"), aligner=nasty, warnings=(nasty,),
                        excluded=((nasty, nasty),))
    for text in (render(alignment), render_document(alignment, title=nasty)):
        assert "<script" not in text and "alert(\"x\")" not in text
        assert "&lt;script&gt;" in text
        parsed = Parsed(text)
        assert parsed.scripts == 0
        assert parsed.rows[1]["seq"] == 'fly"<a' and parsed.rows[1]["name"] == f"fly {nasty}"


# -------------------------------------------------------------------------- controls


@pytest.mark.parametrize("rows_shown, nt, aa", [("both", True, True), ("aa", False, True),
                                                ("nt", True, False)])
def test_rows_shown(cdk1, rows_shown, nt, aa):
    text = render(cdk1, RenderOptions(rows_shown=rows_shown))
    parsed = Parsed(text)
    for row in cdk1.rows:
        cells = parsed.cells(row.seq_id)
        assert all((cell["nt"] is not None) == nt and (cell["aa"] is not None) == aa
                   for cell in cells)
        # The tooltip still carries the codon, whatever is displayed.
        assert [c.codon for c in row.cells if not c.is_gap] == [
            cell["title"].split(" | ")[4] for cell in cells if not cell["title"].startswith("gap |")]
    assert ("cons" in {row["kind"] for row in parsed.rows}) == aa
    assert ("width:1ch" in text) == (rows_shown == "aa")


@pytest.mark.parametrize("level", ["aa", "codon"])
def test_differences_against_the_reference(cdk1, level):
    parsed = Parsed(render(cdk1, RenderOptions(compare="differences", difference_level=level)))
    reference = cdk1.reference
    assert parsed.sequence(reference.seq_id, "nt") == reference.codons_aligned  # shown in full
    assert parsed.sequence(reference.seq_id, "aa") == reference.protein_aligned
    dotted = shown_synonymous = 0
    for row in cdk1.rows[1:]:
        for cell, model, ref in zip(parsed.cells(row.seq_id), row.cells, reference.cells,
                                    strict=True):
            if model.is_gap:
                assert (cell["nt"], cell["aa"]) == ("---", "-")
                continue
            same_aa = not ref.is_gap and model.aa_display == ref.aa_display
            same_codon = model.codon == ref.codon
            match = same_codon if level == "codon" else same_aa
            if match:
                assert (cell["nt"], cell["aa"]) == ("...", ".")
                assert not cell["aa_classes"]
                dotted += 1
            else:
                assert (cell["nt"], cell["aa"]) == (model.codon, model.aa_display)
                shown_synonymous += same_aa
            assert f"| {model.codon} |" in cell["title"]
    assert dotted > 500
    assert (shown_synonymous > 300) == (level == "codon")
    assert "A dot is the same" in render(cdk1, RenderOptions(compare="differences"))


@pytest.mark.parametrize("scheme", colors.SCHEMES)
def test_colour_schemes(cdk1, scheme):
    text = render(cdk1, RenderOptions(scheme=scheme))
    table = colors.residue_colours(scheme)
    assert len(table) == (0 if scheme == "none" else 20)
    for aa, (background, foreground) in table.items():
        assert f".wm-r{aa}{{background:{background};color:{foreground}}}" in text
        assert colors.contrast(background, foreground) >= 4.5
    assert (".wm-rK{" in text) == (scheme != "none")
    row = cdk1.rows[0]
    column = next(i for i, cell in enumerate(row.cells) if cell.pos == 1)
    assert Parsed(text).cells(row.seq_id)[column]["aa_classes"] == {"wm-rM"}
    assert ".wm-rstop{" in text  # an internal stop is marked in every scheme


def test_categorical_schemes_keep_groups_apart():
    for scheme in ("clustal", "colorblind"):
        table = colors.residue_colours(scheme)
        assert len({table[residues[0]][0] for residues in colors.GROUPS.values()}) == 8
        assert table["I"] == table["L"] == table["V"] and table["K"] != table["D"]
    hydro = colors.residue_colours("hydrophobicity")
    assert colors.luminance(hydro["G"][0]) > colors.luminance(hydro["I"][0])
    with pytest.raises(ValueError):
        colors.residue_colours("rainbow")


def test_nucleotide_colours_are_optional(cdk1):
    plain = render(cdk1)
    coloured = render(cdk1, RenderOptions(nucleotide_colours=True))
    assert "<u" not in plain and ".wm-nA{" not in plain
    assert '<u class="wm-nA">A</u>' in coloured and ".wm-nT{" in coloured
    parsed = Parsed(coloured)
    assert parsed.sequence(cdk1.rows[3].seq_id, "nt") == cdk1.rows[3].codons_aligned
    for colour in colors.NUCLEOTIDES.values():
        assert colors.contrast(colour, colors.PANEL_BACKGROUND) >= 4.5


def test_unreliable_columns_are_greyed_and_never_highlighted(cdk1):
    stats = cdk1.columns
    parsed = Parsed(render(cdk1, RenderOptions(identity_threshold=0.75)))
    assert not all(stats.reliable) and any(stats.reliable)
    for row in parsed.rows:
        if row["kind"] == "ruler":
            continue
        for i, cell in enumerate(row["cells"]):
            assert ("wm-u" in cell["classes"]) == (not stats.reliable[i])
            assert ("wm-h" in cell["classes"]) == (stats.reliable[i]
                                                   and stats.identity[i] >= 0.75)
    plain = Parsed(render(cdk1))
    assert not any("wm-h" in cell["classes"] for row in plain.rows for cell in row["cells"])


def test_windowed_layout_shows_the_requested_columns(cdk1):
    options = RenderOptions(layout="windowed", window_start=101, window_width=40)
    text = render(cdk1, options)
    parsed = Parsed(text)
    assert parsed.blocks == [(101, 140)] and "Showing columns 101-140 of 336." in text
    row = cdk1.rows[0]
    assert parsed.sequence(row.seq_id, "nt") == row.codons_aligned[300:420]
    assert parsed.cells(row.seq_id)[0]["title"].split(" | ")[-2] == "column 101"
    # Out-of-range requests are clamped.
    assert column_ranges(cdk1, replace(options, window_start=900)) == [range(335, 336)]
    assert column_ranges(cdk1, replace(options, window_start=-5)) == [range(40)]
    assert column_ranges(cdk1, replace(options, window_start=320)) == [range(319, 336)]


def test_default_layout_depends_on_size(cdk1):
    assert choose_layout(cdk1, RenderOptions()) == "scroll"
    big = align(run("tin", stringency="all").records, "msa")
    assert len(big.rows) * big.n_columns > MAX_SCROLL_CELLS
    assert choose_layout(big, RenderOptions()) == "windowed"
    assert choose_layout(big, RenderOptions(layout="scroll")) == "scroll"
    parsed = Parsed(render(big))
    assert parsed.view["data-layout"] == "windowed" and parsed.blocks == [(1, 150)]


def test_pairwise_header_and_identity_window():
    records = run("Cdk1").records
    alignment = align(records, "pairwise")
    text = render(alignment)
    assert "Pairwise alignment: 2 sequences, 297 codon columns." in text
    assert "Identity 71.7% (213/297)" in text and "Similarity 84.2%" in text
    parsed = Parsed(text)
    assert [row["name"] for row in parsed.rows if row["kind"] == "ident"] == [
        "identity (10-codon window)"]
    assert "wm-ref" in parsed.rows[1]["classes"]
    unrelated = align([records[0], run("tin").records[1]], "pairwise")
    assert "Warning: low identity" in render(unrelated)
    assert "Warning" not in render(unrelated, RenderOptions(header=False))


def test_qc_badge_has_text_and_a_tooltip():
    base = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    clean = from_protein("clean", base, species="fly", role="query")
    cds = clean.cds[:-3]
    stop = make_record("stop", cds[:30] + "TAG" + cds[33:] + "TAA", species="mouse")
    parsed = Parsed(render(align([clean, stop, gpx1()], "msa")))
    by_seq = {row["seq"]: row for row in parsed.rows if row["kind"] == "seq"}
    assert by_seq[clean.seq_id]["badge"] is None
    assert by_seq[stop.seq_id]["badge"].startswith("QC flags: internal_stop")
    assert by_seq[stop.seq_id]["name"] == "mouse stop"  # the badge text is separate
    assert ">QC</span>" in render(align([clean, stop], "msa"))
    stops = [cell for cell in parsed.cells(stop.seq_id) if cell["aa"] == "*"]
    assert len(stops) == 1 and stops[0]["aa_classes"] == {"wm-rstop"}
    assert "| stop | TAG |" in stops[0]["title"]
    sec = [cell for cell in parsed.cells(gpx1().seq_id) if cell["aa"] == "U"]
    assert len(sec) == 1 and "Sec (U) | TGA" in sec[0]["title"]


def test_small_inputs_and_bad_options(cdk1):
    assert "No sequences to show." in render(align([], "msa"))
    one = align(run("rpr").records, "msa")
    parsed = Parsed(render(one))
    assert parsed.sequence(one.rows[0].seq_id, "aa") == one.rows[0].protein_aligned
    for bad in ({"layout": "grid"}, {"rows_shown": "codons"}, {"compare": "diff"},
                {"difference_level": "base"}, {"scheme": "rainbow"},
                {"identity_threshold": 80}, {"window_width": 0}):
        with pytest.raises(ValueError):
            RenderOptions(**bad)
    without = render(cdk1, RenderOptions(header=False, notes=False))
    assert "wm-head" not in without.split("</style>")[1]
    assert "isoform" in render(cdk1) and "isoform" not in without


# ---------------------------------------------------------------------------- export


def test_standalone_document_is_wrapped_and_complete(cdk1, tmp_path):
    text = render_document(cdk1, title="Cdk1 (FBgn0004106)")
    assert text.startswith("<!DOCTYPE html>") and text.rstrip().endswith("</html>")
    assert '<meta charset="utf-8">' in text and "<title>Cdk1 (FBgn0004106)</title>" in text
    parsed = Parsed(text)
    assert parsed.view["data-layout"] == "wrapped" and len(parsed.blocks) == 12
    assert parsed.scripts == 0 and "http" not in text
    for row in cdk1.rows:
        assert parsed.sequence(row.seq_id, "nt") == row.codons_aligned
    path = write_alignment_html(cdk1, "FBgn0004106", tmp_path / "new")
    assert path.name == "FBgn0004106_alignment.html"
    assert "<title>FBgn0004106 alignment</title>" in path.read_text(encoding="utf-8")
    scroll = render_document(cdk1, RenderOptions(layout="scroll", scheme="none"))
    assert Parsed(scroll).view["data-layout"] == "scroll"


def test_cli_html(tmp_path, capsys):
    assert run_cli("Cdk1", "--align", "msa", "--html", out=tmp_path) == 0
    page = (tmp_path / "FBgn0004106_alignment.html").read_text(encoding="utf-8")
    assert "<title>Cdk1 (FBgn0004106): multiple codon alignment</title>" in page
    parsed = Parsed(page)
    fasta = (tmp_path / "FBgn0004106_codon_aligned.fasta").read_text().split(">")[1:]
    for block in fasta:
        header, *lines = block.strip().split("\n")
        assert parsed.sequence(header.split()[0], "nt") == "".join(lines)
    assert "FBgn0004106_alignment.html" in capsys.readouterr().out

    assert run_cli("Cdk1", "--align", "pairwise", "--html", out=tmp_path) == 0
    name = "FBgn0004106_Dmel_FBtr0080051_vs_Hsap_ENST00000395284_alignment.html"
    assert "pairwise codon alignment" in (tmp_path / name).read_text(encoding="utf-8")
    # One alignable sequence: no alignment, so no page either.
    assert run_cli("rpr", "--align", "msa", "--html", out=tmp_path) == 0
    assert not list(tmp_path.glob("FBgn0011706*alignment*"))


def options_for(*flags):
    parser = cli.build_parser()
    return html_options(parser, parser.parse_args(["Cdk1", "--align", "msa", *flags]))


def test_html_flags_build_render_options(capsys):
    assert options_for() is None
    assert options_for("--html") == RenderOptions(layout="wrapped")
    assert options_for(
        "--html", "--html-layout", "scroll", "--html-rows", "aa", "--html-compare",
        "differences", "--html-level", "codon", "--html-scheme", "colorblind",
        "--html-nt-colors", "--html-highlight", "80",
    ) == RenderOptions(layout="scroll", rows_shown="aa", compare="differences",
                       difference_level="codon", scheme="colorblind",
                       nucleotide_colours=True, identity_threshold=0.8)
    assert options_for("--html", "--html-wrap", "60") == RenderOptions(
        layout="wrapped", wrap_width=60)
    assert options_for("--html", "--html-window", "101", "40") == RenderOptions(
        layout="windowed", window_start=101, window_width=40)
    assert options_for("--html", "--html-highlight", "0").identity_threshold == 0
    # A display flag without --html is a usage error that names the flag.
    with pytest.raises(SystemExit) as error:
        options_for("--html-scheme", "none", "--html-rows", "aa")
    assert error.value.code == 2
    assert "--html-rows, --html-scheme need --html" in capsys.readouterr().err


def test_cli_html_display_flags(tmp_path, cdk1):
    assert run_cli("Cdk1", "--align", "msa", "--html", "--html-layout", "scroll",
                   "--html-scheme", "none", "--html-compare", "differences",
                   "--html-level", "codon", "--html-nt-colours", "--html-highlight", "75",
                   out=tmp_path) == 0
    page = (tmp_path / "FBgn0004106_alignment.html").read_text(encoding="utf-8")
    assert page == render_document(
        cdk1, RenderOptions(layout="scroll", scheme="none", compare="differences",
                            difference_level="codon", nucleotide_colours=True,
                            identity_threshold=0.75),
        "Cdk1 (FBgn0004106): multiple codon alignment")
    parsed = Parsed(page)
    assert parsed.view["data-layout"] == "scroll" and parsed.blocks == [(1, 336)]
    assert ".wm-rK{" not in page and ".wm-nA{" in page
    assert "..." in parsed.sequence(cdk1.rows[1].seq_id, "nt")
    assert any("wm-h" in cell["classes"] for cell in parsed.cells(cdk1.rows[0].seq_id))

    assert run_cli("Cdk1", "--align", "pairwise", "--html", "--html-rows", "aa",
                   "--html-wrap", "60", out=tmp_path) == 0
    name = "FBgn0004106_Dmel_FBtr0080051_vs_Hsap_ENST00000395284_alignment.html"
    parsed = Parsed((tmp_path / name).read_text(encoding="utf-8"))
    assert parsed.blocks[0] == (1, 60) and parsed.view["data-layout"] == "wrapped"
    assert all(cell["nt"] is None for cell in parsed.cells("Dmel_FBtr0080051"))


# ------------------------------------------------------------------- size and printing


def test_cell_markup_stays_small(cdk1):
    """A guard on the HTML size: the app sends the whole view on every display change."""
    cells = len(cdk1.rows) * cdk1.n_columns
    sizes = {}
    for rows_shown in ("both", "aa", "nt"):
        text = render(cdk1, RenderOptions(layout="scroll", rows_shown=rows_shown))
        sizes[rows_shown] = len(text.encode("utf-8")) / cells
        # One element per cell, plus one for the amino acid; no element for the codon.
        elements = sum(len(row["cells"]) for row in Parsed(text).rows if row["kind"] == "seq")
        assert elements == cells
        assert text.count("<i") == (0 if rows_shown == "nt" else cells + cdk1.n_columns)
    assert sizes["both"] < 150 and sizes["aa"] < 150 and sizes["nt"] < 135  # was 208
    human = cdk1.rows[1]
    column = next(i for i, cell in enumerate(human.cells) if cell.pos == 1)
    assert ('<b title="human CDK1 | HGNC:1722 | ENST00000395284 | Met (M) | ATG | column '
            f'{column + 1} | codon 1">ATG<i class="wm-rM">M</i></b>') in render(cdk1)
    # The identity bar is one element per column: a class for its height, and a tooltip.
    bars = [cell for row in Parsed(render(cdk1)).rows if row["kind"] == "ident"
            for cell in row["cells"]]
    full = cdk1.columns.identity.index(1.0)
    assert "wm-b10" in bars[full]["classes"] and ".wm-b10{border-bottom-width:14.0px}" in \
        render(cdk1)


def test_print_rules_fit_the_block_to_the_paper(cdk1):
    def print_rules(options=None):
        text = render_document(cdk1, options)
        head = text[:text.index("</head>")]
        return head[head.index("@page"):]

    default = print_rules()
    # Selectors start with "body" so they beat the fragment's own rules, which come later.
    assert "body .wm-block{break-inside:avoid" in default
    assert "body .wm-scroll{overflow:visible" in default
    assert "print-color-adjust:exact" in default and "@page{size:portrait;margin:10mm}" in default
    # 30 codons and the names are 127 characters: too wide for a page at 13px.
    assert block_width(cdk1, RenderOptions(layout="wrapped")) == pytest.approx(16 + 3 + 30 * 3.6)
    size = float(re.search(r"font-size:([\d.]+)px", default).group(1))
    assert 8 <= size < 13
    assert block_width(cdk1, RenderOptions(layout="wrapped")) * 0.62 * size <= 718
    # Narrow blocks keep the screen size; blocks too wide for portrait turn the page.
    assert "font-size:13px" in print_rules(RenderOptions(layout="wrapped", rows_shown="aa"))
    wide = print_rules(RenderOptions(layout="wrapped", wrap_width=60))
    assert "@page{size:landscape;" in wide
    size = float(re.search(r"font-size:([\d.]+)px", wide).group(1))
    assert block_width(cdk1, RenderOptions(layout="wrapped", wrap_width=60)) * 0.62 * size <= 980
    assert "font-size:6px" in print_rules(RenderOptions(layout="scroll"))  # the floor

    # A layout too wide for the paper at that floor prints a note; on screen it is hidden.
    scroll = render_document(cdk1, RenderOptions(layout="scroll"))
    assert f'<p class="wm-print-note">{escape(PRINT_CLIPPED)}</p>' in scroll
    assert ".wm-print-note{display:none" in scroll
    assert "body .wm-print-note{display:block}" in scroll
    assert '<p class="wm-print-note">' not in render_document(cdk1)

    # A block taller than a page cannot be kept whole: then the rows are, and it may break.
    tall = align([from_protein(f"s{i}", "MKT" + "ACDEFGHIKL"[i % 10] * 3 + "W")
                  for i in range(70)], "msa")
    assert block_lines(tall, RenderOptions(layout="wrapped")) == 70 * 2 + 4
    rules = render_document(tall)
    assert "body .wm-row{break-inside:avoid" in rules
    assert "body .wm-block{break-inside:avoid" not in rules
    # One line per sequence halves the height: 30 rows fit a page that way, not with both.
    thirty = align([from_protein(f"s{i}", "MKT" + "ACDEFGHIKL"[i % 10] * 3 + "W")
                    for i in range(30)], "msa")
    assert "body .wm-row{break-inside:avoid" in render_document(thirty)
    assert "body .wm-block{break-inside:avoid" in render_document(
        thirty, RenderOptions(layout="wrapped", rows_shown="aa"))
    assert "@page" in render_document(align([], "msa"))
    assert "@page" not in render(cdk1) and "@media" not in render(cdk1)


def test_fit_options_keeps_an_interactive_view_within_a_cell_limit(cdk1):
    cells = cell_count(cdk1)
    assert cells == 8 * 336 < MAX_SCROLL_CELLS < MAX_FULL_CELLS
    for layout in (None, "scroll", "wrapped", "windowed"):
        options = RenderOptions(layout=layout)
        assert fit_options(cdk1, options) is options  # nothing to change at this size

    # Too large for a layout that draws everything: a window, narrowed to fit.
    for layout in ("scroll", "wrapped"):
        fitted = fit_options(cdk1, RenderOptions(layout=layout, scheme="colorblind"), 1000)
        assert (fitted.layout, fitted.window_width, fitted.scheme) == ("windowed", 125,
                                                                      "colorblind")
        (columns,) = column_ranges(cdk1, fitted)
        assert len(cdk1.rows) * len(columns) <= 1000
    # A window is only narrowed, never widened, and never below the minimum.
    narrow = RenderOptions(layout="windowed", window_width=40, window_start=200)
    assert fit_options(cdk1, narrow, 1000) is narrow
    assert fit_options(cdk1, RenderOptions(layout="windowed"), 1000).window_width == 125
    assert fit_options(cdk1, RenderOptions(), 8).window_width == MIN_WINDOW_WIDTH
    # The size estimate is within the measured range for the real page.
    actual = len(render(cdk1, RenderOptions(layout="scroll", header=False, notes=False)))
    assert 0.6 < html_megabytes(cdk1) * 1e6 / actual < 1.4
