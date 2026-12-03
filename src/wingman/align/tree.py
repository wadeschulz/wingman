"""A quick distance tree of an MSA (SPEC.md section 5, "Tree (stretch)").

Neighbour joining on BLOSUM62 distances, rooted at the midpoint and ladderized.
It is a picture of how similar the aligned proteins are, not a phylogeny: there
is no substitution model and no support value, and the distance of a pair is
taken over the columns in which neither row has a gap.

Biopython computes the distances and joins the neighbours. Rooting and
ordering are done here, because ``Tree.root_at_midpoint`` of Biopython 1.88
raises ``UnboundLocalError`` when every distance is zero and does not put the
root at the midpoint of the tree it is given (tried on the Cdk1 alignment).
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from itertools import pairwise

from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import (
    DistanceCalculator,
    DistanceMatrix,
    DistanceTreeConstructor,
)
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from wingman.align.translate import CodonAlignment

MIN_ROWS = 3
MATRIX = "blosum62"
METHOD = "neighbour joining on BLOSUM62 distances, midpoint rooted"
_EPSILON = 1e-12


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


def tree_available(alignment: CodonAlignment) -> bool:
    """Whether ``build_tree`` accepts ``alignment``: MSA mode with at least three rows."""
    return alignment.mode == "msa" and len(alignment.rows) >= MIN_ROWS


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


def distances(sequences: list[str]) -> list[list[float]]:
    """The symmetric matrix of BLOSUM62 distances between aligned protein rows.

    A distance is ``1 - score / best score`` over the columns in which neither
    row has a gap (Biopython's ``DistanceCalculator``). Two rows that share no
    such column are at distance 1, the largest value. The values are clamped to
    0..1: ``X`` scores -1 against itself in BLOSUM62, so a pair of rows made
    mostly of placeholders can otherwise fall outside that range.
    """
    # Rows are named by position: Biopython keys the matrix by ID, so equal IDs would
    # collapse, and the real ones are long and hold characters some of its paths rewrite.
    names = [f"r{index}" for index in range(len(sequences))]
    msa = MultipleSeqAlignment([SeqRecord(Seq(sequence), id=name)
                                for name, sequence in zip(names, sequences, strict=True)])
    matrix = DistanceCalculator(MATRIX).get_distance(msa)
    return [[0.0 if a == b else min(1.0, max(0.0, float(matrix[a, b]))) for b in names]
            for a in names]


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
