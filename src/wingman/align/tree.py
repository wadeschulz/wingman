# SPDX-License-Identifier: GPL-3.0-or-later
"""A quick distance tree of an MSA (SPEC.md section 5, "Tree (stretch)").

Neighbour joining on BLOSUM62 distances, rooted at the midpoint and ladderized.
It is a picture of how similar the aligned proteins are, not a phylogeny: there
is no substitution model and no support value, and the distance of a pair is
taken over the columns in which neither row has a gap.

Biopython joins the neighbours. The distances are Biopython's definition,
computed here with numpy for speed. Rooting and ordering are done here too, because ``Tree.root_at_midpoint`` of Biopython 1.88
raises ``UnboundLocalError`` when every distance is zero and does not put the
root at the midpoint of the tree it is given (tried on the Cdk1 alignment).
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from Bio.Align import substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from wingman.align.translate import CodonAlignment

MIN_ROWS = 3
MAX_ROWS = 300  # neighbour joining is cubic: 5 s for 300 rows, minutes for 1000
MATRIX = "blosum62"
SKIPPED = ("-", "*")  # letters that take a column out of a pair's distance
METHOD = "neighbour joining on BLOSUM62 distances, midpoint rooted"
_EPSILON = 1e-12
_NUMBER = {3: "three"}


@dataclass(frozen=True)
class TreeNode:
    """A node of the rooted tree. A leaf has a ``seq_id`` and no children."""

    branch_length: float  # to the parent, never negative; 0 for the root
    children: tuple[TreeNode, ...] = ()
    seq_id: str | None = None  # leaves only
    label: str | None = None  # leaves only: "species symbol", as in the codon view
    is_reference: bool = False

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> Iterator[TreeNode]:
        """The leaves under this node, in drawing order (top to bottom)."""
        if self.is_leaf:
            yield self
        for child in self.children:
            yield from child.leaves()

    @property
    def height(self) -> float:
        """The longest distance from this node down to a leaf."""
        return max((child.branch_length + child.height for child in self.children),
                   default=0.0)


@dataclass(frozen=True)
class Tree:
    root: TreeNode
    method: str = METHOD

    @property
    def leaves(self) -> tuple[TreeNode, ...]:
        return tuple(self.root.leaves())

    @property
    def leaf_order(self) -> tuple[str, ...]:
        """The ``seq_id`` of every leaf, in drawing order."""
        return tuple(leaf.seq_id for leaf in self.leaves)

    @property
    def height(self) -> float:
        """The distance from the root to the farthest leaf."""
        return self.root.height


def tree_problem(alignment: CodonAlignment) -> str | None:
    """Why no tree is offered for ``alignment``, as a sentence; None if one is.

    A tree needs MSA mode and ``MIN_ROWS`` to ``MAX_ROWS`` rows. ``build_tree``
    itself has no upper limit; it only gets slow.
    """
    if alignment.mode != "msa" or len(alignment.rows) < MIN_ROWS:
        return f"The tree needs a multiple alignment of at least {_NUMBER[MIN_ROWS]} sequences."
    if len(alignment.rows) > MAX_ROWS:
        return (f"The tree is limited to {MAX_ROWS} sequences; this alignment has "
                f"{len(alignment.rows)}. Select fewer rows on the Orthologs tab.")
    return None


def tree_available(alignment: CodonAlignment) -> bool:
    """Whether a tree is offered: MSA mode with ``MIN_ROWS`` to ``MAX_ROWS`` rows."""
    return tree_problem(alignment) is None


def build_tree(alignment: CodonAlignment) -> Tree:
    """The distance tree of an MSA with at least three rows.

    The result does not depend on the order of the rows. Raises ``ValueError``
    for a pairwise alignment or fewer than three rows.
    """
    if alignment.mode != "msa":
        raise ValueError("a tree needs a multiple alignment; this one is "
                         f"{alignment.mode}")
    if len(alignment.rows) < MIN_ROWS:
        raise ValueError(f"a tree needs at least {MIN_ROWS} sequences; this alignment has "
                         f"{len(alignment.rows)}")
    # A fixed row order, so that ties are broken the same way whatever order the rows came in.
    rows = sorted(alignment.rows, key=lambda row: row.seq_id)
    graph, lengths = _neighbour_joining(
        ["".join(cell.aa_aligner for cell in row.cells) for row in rows])
    root = _midpoint(graph, lengths, len(rows))

    def node(index: int, parent: int | None, length: float) -> TreeNode:
        if index < len(rows):
            row = rows[index]
            return TreeNode(length, (), row.seq_id, row.label, row.is_reference)
        children = [node(other, index, lengths[_edge(index, other)])
                    for other in graph[index] if other != parent]
        # Ladderize: the smaller clade first; a tie goes to the clade with the lowest seq_id.
        children.sort(key=lambda child: (sum(1 for _ in child.leaves()),
                                         min(leaf.seq_id for leaf in child.leaves())))
        return TreeNode(length, tuple(children))

    return Tree(node(root, None, 0.0))


def newick(tree: Tree) -> str:
    """``tree`` in Newick format, one line ending in ``;``, leaves named by ``seq_id``.

    Branch lengths are the tree's own (BLOSUM62 distance); the root has none.
    A ``seq_id`` holds only ``[A-Za-z0-9_.-]``, so no name needs quoting.
    """
    def write(node: TreeNode, is_root: bool = False) -> str:
        name = node.seq_id or ""
        inner = f"({','.join(write(child) for child in node.children)})" if node.children else ""
        return f"{inner}{name}" + ("" if is_root else f":{node.branch_length:.6g}")

    return write(tree.root, is_root=True) + ";"


def tree_order(alignment: CodonAlignment, tree: Tree) -> list[str]:
    """The alignment's ``seq_id`` values in tree order, with the reference row first.

    Raises ``ValueError`` if the tree was not built from these rows.
    """
    row_ids = [row.seq_id for row in alignment.rows]
    if sorted(row_ids) != sorted(tree.leaf_order):
        raise ValueError("the tree was not built from the rows of this alignment")
    reference = alignment.reference
    first = [reference.seq_id] if reference is not None else []
    return first + [seq_id for seq_id in tree.leaf_order if seq_id not in first]


def _score_table() -> tuple[dict[str, int], np.ndarray]:
    """BLOSUM62 as an array, with a last row and column of zeros for skipped letters."""
    matrix = substitution_matrices.load(MATRIX.upper())
    size = len(matrix.alphabet)
    table = np.zeros((size + 1, size + 1))
    table[:size, :size] = np.asarray(matrix)
    index = {letter: position for position, letter in enumerate(matrix.alphabet)}
    index.update(dict.fromkeys(SKIPPED, size))
    return index, table


def distances(sequences: list[str]) -> list[list[float]]:
    """The symmetric matrix of BLOSUM62 distances between aligned protein rows.

    A distance is ``1 - score / best score`` over the columns in which neither
    row has a gap or a stop, where the best score is the larger of the two rows'
    scores against themselves: the definition of Biopython's
    ``DistanceCalculator("blosum62")``, computed here with numpy because the
    Biopython loop takes minutes for a few hundred rows. Two rows that share no
    such column are at distance 1, the largest value. The values are clamped to
    0..1: ``X`` scores -1 against itself in BLOSUM62, so a pair of rows made
    mostly of placeholders can otherwise fall outside that range.

    Raises ``ValueError`` for rows of unequal length or a letter BLOSUM62 lacks.
    """
    n = len(sequences)
    if n == 0:
        return []
    if len({len(sequence) for sequence in sequences}) > 1:
        raise ValueError("the rows of an alignment must have one length")
    index, table = _score_table()
    try:
        codes = np.array([[index[letter] for letter in sequence] for sequence in sequences],
                         dtype=np.intp).reshape(n, len(sequences[0]))
    except KeyError as e:
        raise ValueError(f"letter {e.args[0]!r} is not in {MATRIX.upper()}") from None
    present = (codes != len(table) - 1).astype(float)  # 1 where the row has a residue
    own = table.diagonal()[codes]  # each residue scored against itself; 0 where skipped
    # best[i, j]: row i against itself over the columns where row j has a residue too.
    best = own @ present.T
    best = np.maximum(best, best.T)
    score = np.zeros((n, n))
    for i in range(n - 1):
        score[i, i + 1:] = table[codes[i], codes[i + 1:]].sum(axis=1)
    score += score.T
    with np.errstate(divide="ignore", invalid="ignore"):
        distance = np.where(best == 0, 1.0, 1.0 - score / best)
    distance = np.clip(distance, 0.0, 1.0)
    np.fill_diagonal(distance, 0.0)
    return distance.tolist()


def _edge(a: int, b: int) -> tuple[int, int]:
    return (a, b) if a < b else (b, a)


def _neighbour_joining(sequences: list[str]) -> tuple[dict[int, list[int]],
                                                      dict[tuple[int, int], float]]:
    """The unrooted neighbour-joining tree as a graph.

    Nodes 0..n-1 are the sequences in the order given; inner nodes follow.
    Returns the neighbours of every node and the length of every edge, with
    negative lengths (which neighbour joining can produce) raised to 0.
    """
    n = len(sequences)
    values = distances(sequences)
    names = [f"r{index}" for index in range(n)]
    matrix = DistanceMatrix(names, [[values[i][j] for j in range(i + 1)] for i in range(n)])
    joined = DistanceTreeConstructor().nj(matrix)

    graph: dict[int, list[int]] = {index: [] for index in range(n)}
    lengths: dict[tuple[int, int], float] = {}
    counter = iter(range(n, 2 * n))

    def walk(clade, parent: int | None) -> None:
        index = int(clade.name[1:]) if clade.is_terminal() else next(counter)
        graph.setdefault(index, [])
        if parent is not None:
            graph[parent].append(index)
            graph[index].append(parent)
            lengths[_edge(parent, index)] = max(0.0, float(clade.branch_length or 0.0))
        for child in clade.clades:
            walk(child, index)

    walk(joined.root, None)
    return graph, lengths


def _midpoint(graph: dict[int, list[int]], lengths: dict[tuple[int, int], float],
              n_leaves: int) -> int:
    """Put the root halfway along the longest leaf-to-leaf path and return its node.

    If the midpoint falls on an inner node, that node is the root; otherwise the
    edge it falls on is split by a new node, which ``graph`` and ``lengths`` gain.
    With every distance zero the first inner node on the path is the root.
    """
    best: tuple[float, list[int]] | None = None
    for start in range(n_leaves):
        paths = _paths(graph, start)
        for end in range(start + 1, n_leaves):
            total = sum(lengths[_edge(a, b)] for a, b in pairwise(paths[end]))
            if best is None or total > best[0]:  # a tie keeps the first pair
                best = (total, paths[end])
    assert best is not None
    total, path = best
    half = total / 2
    travelled = 0.0
    for a, b in pairwise(path):
        if a >= n_leaves and abs(travelled - half) <= _EPSILON:
            return a
        length = lengths[_edge(a, b)]
        if travelled + length - half > _EPSILON:
            root = max(graph) + 1
            graph[a][graph[a].index(b)] = root
            graph[b][graph[b].index(a)] = root
            graph[root] = [a, b]
            del lengths[_edge(a, b)]
            lengths[_edge(a, root)] = half - travelled
            lengths[_edge(root, b)] = travelled + length - half
            return root
        travelled += length
    # Only rounding can bring us here: the midpoint is at the last inner node of the path.
    return path[-2]


def _paths(graph: dict[int, list[int]], start: int) -> dict[int, list[int]]:
    """The path from ``start`` to every node of the tree."""
    paths = {start: [start]}
    stack = [start]
    while stack:
        node = stack.pop()
        for other in graph[node]:
            if other not in paths:
                paths[other] = [*paths[node], other]
                stack.append(other)
    return paths
