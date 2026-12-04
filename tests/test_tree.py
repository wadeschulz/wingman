"""The distance tree (Phase 7): its construction, the row order it gives, and the SVG."""

import random
import xml.etree.ElementTree as ET
from dataclasses import replace
from itertools import combinations

import pytest

from test_align import from_protein, rows_from, run
from wingman.align import AlignParams, align
from wingman.align.stats import column_stats
from wingman.align.translate import CodonAlignment
from wingman.align.tree import (
    METHOD,
    Tree,
    TreeNode,
    build_tree,
    distances,
    newick,
    tree_available,
    tree_order,
    tree_problem,
)
from wingman.viewer import colors
from wingman.viewer.tree import TREE_CAPTION, render_tree, scale_length

SVG = "{http://www.w3.org/2000/svg}"
VERTEBRATES = {"human", "mouse", "rat", "zebrafish", "xtropicalis"}


def hand(aligned, **kw):
    """A CodonAlignment of hand-written aligned proteins (``-`` for gaps)."""
    rows = rows_from(aligned, **kw)
    return CodonAlignment("msa", tuple(rows), column_stats(rows), None, AlignParams(), "hand")


def nodes(node):
    yield node
    for child in node.children:
        yield from nodes(child)


def depths(node, depth=0.0):
    """seq_id -> distance from ``node`` for every leaf under it."""
    if node.is_leaf:
        return {node.seq_id: depth + 0.0}
    found = {}
    for child in node.children:
        found.update(depths(child, depth + child.branch_length))
    return found


def leaf_distances(node):
    """{frozenset of two seq_ids: path length} for the leaves under ``node``."""
    found = {}
    below = [depths(child, child.branch_length) for child in node.children]
    for a, b in combinations(below, 2):
        for id_a, depth_a in a.items():
            for id_b, depth_b in b.items():
                found[frozenset((id_a, id_b))] = depth_a + depth_b
    for child in node.children:
        found.update(leaf_distances(child))
    return found


def clades(tree):
    """The leaf set under every inner node."""
    return {frozenset(leaf.seq_id for leaf in node.leaves())
            for node in nodes(tree.root) if not node.is_leaf}


def check_tree(alignment, tree):
    """The properties every tree has."""
    assert sorted(tree.leaf_order) == sorted(row.seq_id for row in alignment.rows)
    assert len(set(tree.leaf_order)) == len(alignment.rows)
    by_id = {row.seq_id: row for row in alignment.rows}
    for node in nodes(tree.root):
        assert node.branch_length >= 0
        if node.is_leaf:
            row = by_id[node.seq_id]
            assert (node.label, node.is_reference) == (row.label, row.is_reference)
        else:
            assert len(node.children) >= 2 and node.seq_id is None and node.label is None
            # Ladderized: the clades of a node come in order of size.
            sizes = [sum(1 for _ in child.leaves()) for child in node.children]
            assert sizes == sorted(sizes)
    assert tree.root.branch_length == 0
    # Midpoint rooted: the two deepest leaves on different sides of the root are equally
    # deep, and no two leaves are farther apart than those two.
    deepest = sorted((max(depths(child, child.branch_length).values())
                      for child in tree.root.children), reverse=True)
    assert deepest[0] == pytest.approx(deepest[1], abs=1e-9)
    assert tree.height == pytest.approx(deepest[0])
    assert max(leaf_distances(tree.root).values()) == pytest.approx(2 * tree.height, abs=1e-9)


@pytest.mark.parametrize("query, n", [("Cdk1", 8), ("tin", 13)])
def test_tree_of_a_recorded_alignment(query, n):
    alignment = align(run(query).records, "msa")
    assert tree_available(alignment)
    tree = build_tree(alignment)
    assert len(tree.leaves) == len(alignment.rows) == n
    check_tree(alignment, tree)
    assert tree.height > 0 and tree.method == METHOD
    assert sum(leaf.is_reference for leaf in tree.leaves) == 1
    assert build_tree(alignment) == tree


def test_cdk1_vertebrates_group_apart_from_yeast_and_worm():
    alignment = align(run("Cdk1").records, "msa")
    tree = build_tree(alignment)
    vertebrates = frozenset(row.seq_id for row in alignment.rows
                            if row.record.species.token in VERTEBRATES)
    assert len(vertebrates) == 5
    assert vertebrates in clades(tree)
    rodents = frozenset(row.seq_id for row in alignment.rows
                        if row.record.species.token in ("mouse", "rat"))
    assert rodents in clades(tree)


def test_tree_distances_follow_the_distance_matrix():
    # Neighbour joining is not exact on real data, but the path between two leaves has
    # to track their distance: the closest and the farthest pair agree.
    alignment = align(run("Cdk1").records, "msa")
    rows = alignment.rows
    matrix = distances(["".join(cell.aa_aligner for cell in row.cells) for row in rows])
    expected = {frozenset((rows[i].seq_id, rows[j].seq_id)): matrix[i][j]
                for i, j in combinations(range(len(rows)), 2)}
    found = leaf_distances(build_tree(alignment).root)
    assert found.keys() == expected.keys()
    assert min(found, key=found.get) == min(expected, key=expected.get)
    assert max(found, key=found.get) == max(expected, key=expected.get)
    for pair, distance in expected.items():
        assert found[pair] == pytest.approx(distance, abs=0.05)


def test_additive_distances_are_recovered_exactly():
    # Three rows always fit a tree: every path equals the distance.
    alignment = hand(["MKVLAGWW", "MKVLAGWF", "MRVIAGFF"])
    matrix = distances([row.protein_aligned for row in alignment.rows])
    tree = build_tree(alignment)
    check_tree(alignment, tree)
    ids = [row.seq_id for row in alignment.rows]
    found = leaf_distances(tree.root)
    for i, j in combinations(range(3), 2):
        assert found[frozenset((ids[i], ids[j]))] == pytest.approx(matrix[i][j])


def test_row_order_does_not_change_the_tree():
    records = list(run("tin").records)
    tree = build_tree(align(records, "msa"))
    for seed in (1, 7, 42):
        shuffled = records[:1] + random.Random(seed).sample(records[1:], len(records) - 1)
        assert build_tree(align(shuffled, "msa")) == tree
    # The reference does not matter either, apart from the flag on its leaf.
    alignment = hand(["MKVLAGW", "MKVLAGF", "MRVIAGF", "MRVIGGF"])
    other = hand(["MKVLAGW", "MKVLAGF", "MRVIAGF", "MRVIGGF"], reference=2)
    other = replace(other, rows=other.rows[::-1])

    def plain(node):
        return replace(node, is_reference=False, children=tuple(map(plain, node.children)))

    assert plain(build_tree(other).root) == plain(build_tree(alignment).root)


def test_tree_order_keeps_the_reference_first():
    for query in ("Cdk1", "tin"):
        alignment = align(run(query).records, "msa")
        tree = build_tree(alignment)
        order = tree_order(alignment, tree)
        assert order[0] == alignment.reference.seq_id
        assert sorted(order) == sorted(row.seq_id for row in alignment.rows)
        assert order[1:] == [s for s in tree.leaf_order if s != alignment.reference.seq_id]
    # The fly row of tin is not the first leaf, so the order is not just the leaf order.
    assert order != list(tree.leaf_order)
    # A reference that is not the first row still comes first.
    alignment = hand(["MKVLAGW", "MKVLAGF", "MRVIAGF", "MRVIGGF"], reference=2)
    assert tree_order(alignment, build_tree(alignment))[0] == alignment.rows[2].seq_id
    with pytest.raises(ValueError, match="not built from the rows"):
        tree_order(align(run("Cdk1").records, "msa"), tree)


def test_pairwise_and_small_alignments_are_refused():
    records = run("Cdk1").records
    pairwise = align(records, "pairwise")
    assert not tree_available(pairwise)
    with pytest.raises(ValueError, match="multiple alignment"):
        build_tree(pairwise)
    for n in (1, 2):
        small = align(records[:n], "msa")
        assert not tree_available(small)
        with pytest.raises(ValueError, match="at least 3 sequences"):
            build_tree(small)
    assert tree_available(align(records[:3], "msa"))
    assert "at least three sequences" in tree_problem(pairwise)
    assert tree_problem(align(records[:3], "msa")) is None


@pytest.mark.parametrize("n", [3, 5])
def test_identical_sequences_give_a_tree_of_zero_length(n):
    alignment = hand(["MKVLAGW"] * n)
    tree = build_tree(alignment)
    check_tree(alignment, tree)
    assert tree.height == 0
    assert all(node.branch_length == 0 for node in nodes(tree.root))
    assert tree_order(alignment, tree)[0] == alignment.reference.seq_id
    ET.fromstring(render_tree(tree))


def test_two_identical_rows_among_others():
    alignment = hand(["MKVLAGW", "MKVLAGW", "MRVIAGF", "MRVIGGF"])
    tree = build_tree(alignment)
    check_tree(alignment, tree)
    twins = frozenset(row.seq_id for row in alignment.rows[:2])
    assert twins in clades(tree)
    assert leaf_distances(tree.root)[twins] == 0


def test_rows_that_share_no_column_are_at_the_largest_distance():
    # Rows 0 and 1 have no column in common; each overlaps row 2 perfectly.
    alignment = hand(["MKV---", "---LAG", "MKVLAG"])
    matrix = distances([row.protein_aligned for row in alignment.rows])
    assert matrix == [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    tree = build_tree(alignment)
    check_tree(alignment, tree)  # neighbour joining gives row 2 a branch of -0.5: clamped
    assert tree.height == pytest.approx(0.5)
    # No row overlaps another.
    alignment = hand(["MK----", "--VL--", "----AG"])
    tree = build_tree(alignment)
    check_tree(alignment, tree)
    assert sorted(leaf_distances(tree.root).values()) == [pytest.approx(1.0)] * 3
    ET.fromstring(render_tree(tree))


def test_placeholders_go_to_the_calculator_as_x_and_distances_stay_in_range():
    # A stop inside the CDS is "*" for display and "X" for the aligner and the tree.
    stop = from_protein("s", "MKVLAGW")
    stop = replace(stop, analysis=replace(stop.analysis, protein_display="MK*LAGW"))
    alignment = align([from_protein("a", "MKVLAGW", species="fly", role="query"), stop,
                       from_protein("c", "MRVLAGW", species="mouse")], "msa")
    assert "*" in alignment.rows[1].protein_aligned
    check_tree(alignment, build_tree(alignment))
    # BLOSUM62 scores X against X as -1, which takes Biopython's distance out of 0..1
    # (6, -4 and 7 here).
    assert distances(["XXXXXA", "XXXXXG", "XXXXXX"]) == [
        [0.0, 1.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]]


def parse(svg):
    root = ET.fromstring(svg)
    assert root.tag == f"{SVG}svg"
    return root


def leaf_groups(root):
    return [g for g in root.iter(f"{SVG}g") if "wm-tree-leaf" in g.get("class", "").split()]


@pytest.mark.parametrize("query", ["Cdk1", "tin"])
def test_svg_has_one_label_per_leaf(query):
    alignment = align(run(query).records, "msa")
    tree = build_tree(alignment)
    svg = render_tree(tree)
    assert render_tree(tree) == svg
    root = parse(svg)
    groups = leaf_groups(root)
    assert [g.get("data-seq") for g in groups] == list(tree.leaf_order)
    assert [g.find(f"{SVG}title").text for g in groups] == list(tree.leaf_order)
    assert [g.find(f"{SVG}text").text for g in groups] == [leaf.label for leaf in tree.leaves]
    # Top to bottom, one line each; only the reference is bold.
    ys = [float(g.find(f"{SVG}text").get("y")) for g in groups]
    assert ys == sorted(ys) and len(set(ys)) == len(ys)
    bold = [g for g in groups if g.find(f"{SVG}text").get("font-weight") == "bold"]
    assert [g.get("data-seq") for g in bold] == [alignment.reference.seq_id]
    assert "wm-tree-ref" in bold[0].get("class")
    # Everything stays inside the drawing.
    width, height = float(root.get("width")), float(root.get("height"))
    for line in root.iter(f"{SVG}line"):
        assert 0 <= float(line.get("x1")) <= float(line.get("x2")) <= width
        assert 0 <= float(line.get("y1")) <= float(line.get("y2")) <= height
    assert max(ys) < height
    # A scale bar with a round length, and a panel in the viewer's colours.
    (scale,) = [g for g in root.iter(f"{SVG}g") if g.get("class") == "wm-tree-scale"]
    assert scale.find(f"{SVG}text").text.startswith(f"{scale_length(tree.height):g} ")
    assert root.find(f"{SVG}rect").get("fill") == colors.PANEL_BACKGROUND


def test_svg_branches_are_drawn_to_scale():
    alignment = align(run("Cdk1").records, "msa")
    tree = build_tree(alignment)
    root = parse(render_tree(tree, width=900))
    horizontal = sorted(float(line.get("x2")) - float(line.get("x1"))
                        for line in root.find(f"{SVG}g").iter(f"{SVG}line")
                        if line.get("y1") == line.get("y2"))
    lengths = sorted(node.branch_length for node in nodes(tree.root) if node is not tree.root)
    assert len(horizontal) == len(lengths)
    per_unit = max(horizontal) / max(lengths)
    for drawn, length in zip(horizontal, lengths, strict=True):
        assert drawn == pytest.approx(length * per_unit, abs=0.02)
    # The scale bar uses the same scale.
    (scale,) = [g for g in root.iter(f"{SVG}g") if g.get("class") == "wm-tree-scale"]
    bar = scale.find(f"{SVG}line")
    assert float(bar.get("x2")) - float(bar.get("x1")) == pytest.approx(
        scale_length(tree.height) * per_unit, abs=0.02)


def test_svg_is_escaped_and_has_no_script():
    nasty = '<script>alert("x")</script>&'
    leaves = (TreeNode(0.1, (), 'fly"<a', f"fly {nasty}", True),
              TreeNode(0.1, (), "b&b", "human <b>", False),
              TreeNode(0.2, (), "c", "mouse ]]>", False))
    tree = Tree(TreeNode(0.0, (leaves[0], TreeNode(0.05, leaves[1:]))), method=nasty)
    svg = render_tree(tree)
    assert "<script" not in svg and 'alert("x")' not in svg and "<b>" not in svg
    root = parse(svg)
    groups = leaf_groups(root)
    assert [g.get("data-seq") for g in groups] == ['fly"<a', "b&b", "c"]
    assert [g.find(f"{SVG}text").text for g in groups] == [leaf.label for leaf in leaves]
    assert nasty in root.find(f"{SVG}title").text
    # Nothing but drawing elements, no handlers, no links, no classes without the prefix.
    for element in root.iter():
        assert element.tag.removeprefix(SVG) in {"svg", "title", "rect", "g", "line", "text"}
        assert not any(name.startswith("on") or "href" in name for name in element.attrib)
        assert all(name.startswith("wm-") for name in element.get("class", "").split())
    assert "http" not in svg.replace('xmlns="http://www.w3.org/2000/svg"', "")


def test_svg_through_the_real_pipeline_escapes_a_nasty_symbol():
    nasty = '<script>alert("x")</script>&'
    records = [from_protein("a", "MKVLAGW", species="fly", role="query"),
               from_protein("b", "MKVLAGF"), from_protein("c", "MRVIAGF", species="mouse")]
    records[1] = replace(records[1], mapping=replace(records[1].mapping, symbol=nasty))
    svg = render_tree(build_tree(align(records, "msa")))
    assert "<script" not in svg
    assert f"human {nasty}" in [g.find(f"{SVG}text").text for g in leaf_groups(parse(svg))]


def test_scale_length_is_round():
    assert [scale_length(h) for h in (0.223, 0.43, 1.0, 0.004, 4.0)] == [
        pytest.approx(v) for v in (0.05, 0.1, 0.2, 0.001, 1.0)]


def test_caption_says_what_the_tree_is():
    for words in ("not a phylogeny", "neighbour joining", "BLOSUM62", "midpoint", "gap"):
        assert words in TREE_CAPTION


def biopython_distances(sequences):
    """The reference implementation ``distances`` must agree with (slow: a Python loop)."""
    from Bio.Align import MultipleSeqAlignment
    from Bio.Phylo.TreeConstruction import DistanceCalculator
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    names = [f"r{index}" for index in range(len(sequences))]
    matrix = DistanceCalculator("blosum62").get_distance(MultipleSeqAlignment(
        [SeqRecord(Seq(sequence), id=name) for name, sequence in zip(names, sequences)]))
    return [[0.0 if a == b else min(1.0, max(0.0, float(matrix[a, b]))) for b in names]
            for a in names]


@pytest.mark.parametrize("query", ["Cdk1", "tin", "mt:CoI"])
def test_distances_equal_biopython_on_recorded_alignments(query):
    alignment = align(run(query).records, "msa")
    sequences = ["".join(cell.aa_aligner or "-" for cell in row.cells)
                 for row in alignment.rows]
    assert distances(sequences) == biopython_distances(sequences)


def test_distances_equal_biopython_on_gaps_stops_and_placeholders():
    rng = random.Random(3)
    sequences = ["".join(rng.choice("ACDEFGHIKLMNPQRSTVWYXBZ-*") for _ in range(60))
                 for _ in range(12)] + ["-" * 60, "X" * 60, "XX" + "-" * 58, "*" * 60]
    assert distances(sequences) == biopython_distances(sequences)
    assert distances([]) == [] and distances(["ACD"]) == [[0.0]]
    with pytest.raises(ValueError, match="one length"):
        distances(["ACD", "AC"])
    with pytest.raises(ValueError, match="'U'"):
        distances(["ACD", "ACU"])


def test_tree_is_not_offered_above_the_row_limit(monkeypatch):
    import wingman.align.tree as tree_module

    alignment = align(run("Cdk1").records, "msa")
    monkeypatch.setattr(tree_module, "MAX_ROWS", 7)
    assert not tree_available(alignment)
    assert "limited to 7 sequences; this alignment has 8" in tree_problem(alignment)
    assert len(build_tree(alignment).leaf_order) == 8  # the limit is advice, not a refusal


def test_tree_of_a_few_hundred_rows_is_quick():
    rng = random.Random(1)
    base = [rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(300)]
    records = []
    for index in range(120):
        protein = list(base)
        for _ in range(60):
            protein[rng.randrange(300)] = rng.choice("ACDEFGHIKLMNPQRSTVWY")
        records.append(from_protein(f"s{index}", "M" + "".join(protein)))
    alignment = align(records, "msa")
    import time
    started = time.perf_counter()
    tree = build_tree(alignment)
    assert time.perf_counter() - started < 10  # 0.3 s here; the Biopython loop took 30 s
    assert sorted(tree.leaf_order) == sorted(row.seq_id for row in alignment.rows)


def test_newick_round_trips_through_biopython():
    import io

    from Bio import Phylo

    alignment = align(run("Cdk1").records, "msa")
    tree = build_tree(alignment)
    text = newick(tree)
    assert text.endswith(";") and text.count("(") == text.count(")") and "\n" not in text
    read = Phylo.read(io.StringIO(text), "newick")
    assert [leaf.name for leaf in read.get_terminals()] == list(tree.leaf_order)
    expected = leaf_distances(tree.root)
    assert len(expected) == 28
    for pair, length in expected.items():  # the same tree: every leaf-to-leaf distance agrees
        assert read.distance(*pair) == pytest.approx(length, abs=1e-5)
    assert read.root.branch_length is None  # the root has no length
