# SPDX-License-Identifier: GPL-3.0-or-later
"""Tree -> inline SVG (SPEC.md section 5, "Tree (stretch)").

``render_tree()`` is a pure function. Its output is one ``<svg>`` element with
no JavaScript, no style sheet and no external reference; the colours are fixed
values on a light panel, as in the codon view, and the classes are prefixed
``wm-``. Every interpolated value goes through ``html.escape``.
"""

from __future__ import annotations

import math
from html import escape

from wingman.align.tree import Tree, TreeNode
from wingman.viewer import colors

TREE_CAPTION = (
    "A quick distance-based tree, not a phylogeny: neighbour joining on BLOSUM62 distances, "
    "rooted at the midpoint. The distance between two sequences ignores every column in "
    "which either has a gap, and the branches carry no support values."
)

FONT_FAMILY = "system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif"
BRANCH = colors.BAR
MARGIN = 12  # px around the drawing
LABEL_GAP = 8  # px between a leaf and its label
CHARACTER_WIDTH = 0.62  # of the font size: a generous average, bold included
MIN_PLOT_WIDTH = 160  # px for the branches; the drawing grows rather than squeeze them
SCALE_FRACTION = 0.25  # the scale bar is the largest round length up to this share


def render_tree(tree: Tree, *, width: int = 640, row_height: int = 22,
                font_size: int = 13) -> str:
    """The tree as a rectangular phylogram: one leaf per line, branch lengths to scale.

    ``width`` is the width in px; the drawing is wider if the labels need it. The
    reference leaf is bold. Each leaf is a ``g.wm-tree-leaf`` with a ``data-seq``
    attribute and a ``<title>`` holding its ``seq_id``.
    """
    leaves = tree.leaves
    height = tree.height
    label_width = math.ceil(max(len(leaf.label or "") for leaf in leaves)
                            * font_size * CHARACTER_WIDTH)
    plot_width = max(MIN_PLOT_WIDTH, width - 2 * MARGIN - LABEL_GAP - label_width)
    total_width = plot_width + 2 * MARGIN + LABEL_GAP + label_width
    scale = plot_width / height if height > 0 else 0.0
    top = MARGIN + row_height / 2
    scale_top = MARGIN + len(leaves) * row_height + 10
    total_height = scale_top + (font_size + 14 if height > 0 else 0) + MARGIN - 10

    lines: list[str] = []
    labels: list[str] = []
    row = iter(range(len(leaves)))

    def place(node: TreeNode, x: float) -> float:
        """Draw ``node``, whose branch ends at ``x``, and return its y."""
        if node.is_leaf:
            y = top + next(row) * row_height
            labels.append(_leaf(node, x + LABEL_GAP, y, font_size))
            return y
        ys = [(child, place(child, x + child.branch_length * scale))
              for child in node.children]
        y = (ys[0][1] + ys[-1][1]) / 2
        lines.append(_line(x, ys[0][1], x, ys[-1][1]))
        for child, child_y in ys:
            lines.append(_line(x, child_y, x + child.branch_length * scale, child_y))
        return y

    place(tree.root, MARGIN)
    parts = [
        (f'<svg xmlns="http://www.w3.org/2000/svg" class="wm-tree" role="img" '
         f'width="{_n(total_width)}" height="{_n(total_height)}" '
         f'viewBox="0 0 {_n(total_width)} {_n(total_height)}" '
         f'font-family="{escape(FONT_FAMILY)}" font-size="{_n(font_size)}" '
         f'style="max-width:100%;height:auto">'),
        f"<title>{escape(_summary(tree))}</title>",
        (f'<rect class="wm-tree-panel" width="100%" height="100%" '
         f'fill="{escape(colors.PANEL_BACKGROUND)}"/>'),
        (f'<g class="wm-tree-branches" stroke="{escape(BRANCH)}" stroke-width="1.5" '
         f'stroke-linecap="square" fill="none">'),
        *lines,
        "</g>",
        f'<g class="wm-tree-leaves" fill="{escape(colors.PANEL_TEXT)}">',
        *labels,
        "</g>",
    ]
    if height > 0:
        parts.append(_scale_bar(height, scale, MARGIN, scale_top, font_size))
    parts.append("</svg>")
    return "".join(parts)


def scale_length(height: float) -> float:
    """The largest of 1, 2 or 5 times a power of ten up to a quarter of ``height``."""
    target = height * SCALE_FRACTION
    power = 10.0 ** math.floor(math.log10(target))
    return max(step * power for step in (1, 2, 5) if step * power <= target * (1 + 1e-9))


def _summary(tree: Tree) -> str:
    return f"Distance tree of {len(tree.leaves)} sequences ({tree.method})"


def _n(value: float) -> str:
    """A coordinate: at most two decimals, no trailing zeros."""
    return f"{value:.2f}".rstrip("0").rstrip(".")


def _line(x1: float, y1: float, x2: float, y2: float) -> str:
    return f'<line x1="{_n(x1)}" y1="{_n(y1)}" x2="{_n(x2)}" y2="{_n(y2)}"/>'


def _leaf(node: TreeNode, x: float, y: float, font_size: int) -> str:
    classes = "wm-tree-leaf wm-tree-ref" if node.is_reference else "wm-tree-leaf"
    weight = ' font-weight="bold"' if node.is_reference else ""
    seq_id = escape(node.seq_id or "")
    return (f'<g class="{classes}" data-seq="{seq_id}"><title>{seq_id}</title>'
            f'<text x="{_n(x)}" y="{_n(y + font_size * 0.35)}"{weight}>'
            f"{escape(node.label or '')}</text></g>")


def _scale_bar(height: float, scale: float, x: float, y: float, font_size: int) -> str:
    length = scale_length(height)
    end = x + length * scale
    return (f'<g class="wm-tree-scale" stroke="{escape(colors.MUTED_TEXT)}" stroke-width="1">'
            f"{_line(x, y, end, y)}{_line(x, y - 3, x, y + 3)}{_line(end, y - 3, end, y + 3)}"
            f'<text x="{_n(x)}" y="{_n(y + font_size + 2)}" stroke="none" '
            f'fill="{escape(colors.MUTED_TEXT)}" font-size="{_n(font_size - 2)}">'
            f"{escape(f'{length:g}')} (BLOSUM62 distance)</text></g>")


def tree_document(tree: Tree, **options: int) -> str:
    """``render_tree`` wrapped in a minimal HTML page, for an iframe.

    Streamlit's ``st.html`` removes ``<svg>`` when it sanitises, so the app shows the
    tree with ``st.iframe``. The page has no script and loads nothing.
    """
    return ('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><title>Tree</title>'
            f"<style>html,body{{margin:0;padding:0;background:{colors.PANEL_BACKGROUND}}}"
            f"</style></head><body>{render_tree(tree, **options)}</body></html>\n")
