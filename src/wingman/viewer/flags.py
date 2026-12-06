# SPDX-License-Identifier: GPL-3.0-or-later
"""Command-line flags for the standalone HTML page: ``--html-*`` -> ``RenderOptions``.

The ``wingman`` command calls ``add_html_arguments`` when it builds its parser and
``html_options`` after parsing; nothing here writes a file.
"""

from __future__ import annotations

import argparse
from dataclasses import fields

from wingman.viewer import colors
from wingman.viewer.render import (
    COMPARE,
    DIFFERENCE_LEVELS,
    LAYOUTS,
    ROWS_SHOWN,
    WINDOW_WIDTH,
    WRAP_WIDTH,
    RenderOptions,
)

DEFAULT_LAYOUT = "wrapped"  # the page holds the whole alignment unless told otherwise
_DEFAULTS = {field.name: field.default for field in fields(RenderOptions)}

# dest -> flag, for every flag that changes the page and so needs --html.
FLAGS = {
    "html_layout": "--html-layout",
    "html_wrap": "--html-wrap",
    "html_window": "--html-window",
    "html_rows": "--html-rows",
    "html_compare": "--html-compare",
    "html_level": "--html-level",
    "html_scheme": "--html-scheme",
    "html_nt_colours": "--html-nt-colours",
    "html_highlight": "--html-highlight",
}


def add_html_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the display flags of the HTML page. Every default is None (not given)."""
    group = parser.add_argument_group(
        "HTML page", "display options for the page written by --html")
    group.add_argument("--html-layout", choices=LAYOUTS,
                       help="wrapped: blocks stacked down the page; scroll: one wide block; "
                            f"windowed: one range of columns (default: {DEFAULT_LAYOUT})")
    group.add_argument("--html-wrap", type=int, metavar="CODONS",
                       help=f"codons per block in the wrapped layout (default: {WRAP_WIDTH})")
    group.add_argument("--html-window", type=int, nargs=2, metavar=("START", "WIDTH"),
                       help="first column and number of columns of the windowed layout "
                            f"(default: 1 {WINDOW_WIDTH}); implies --html-layout windowed")
    group.add_argument("--html-rows", choices=ROWS_SHOWN,
                       help="lines per sequence: nucleotides and amino acids, amino acids "
                            f"only, or nucleotides only (default: {_DEFAULTS['rows_shown']})")
    group.add_argument("--html-compare", choices=COMPARE,
                       help="show all residues, or only differences from the reference with "
                            f"matches as dots (default: {_DEFAULTS['compare']})")
    group.add_argument("--html-level", choices=DIFFERENCE_LEVELS,
                       help="with --html-compare differences, what counts as a match: the "
                            "same amino acid or the same codon "
                            f"(default: {_DEFAULTS['difference_level']})")
    group.add_argument("--html-scheme", choices=colors.SCHEMES,
                       help=f"amino-acid colour scheme (default: {_DEFAULTS['scheme']})")
    group.add_argument("--html-nt-colours", "--html-nt-colors", action="store_const",
                       const=True, help="colour the nucleotides by base")
    group.add_argument("--html-highlight", type=float, metavar="PERCENT",
                       help="highlight reliable columns with identity of at least this "
                            "percentage, 0 to 100 (default: no highlighting)")


def html_options(parser: argparse.ArgumentParser, args: argparse.Namespace
                 ) -> RenderOptions | None:
    """The page's options, or None when ``--html`` was not given.

    Ends with a usage error (``parser.error``, exit 2) for a display flag without
    ``--html``, for flags that contradict each other, and for values out of range.
    """
    given = [flag for dest, flag in FLAGS.items() if getattr(args, dest) is not None]
    if not args.html:
        if given:
            parser.error(f"{', '.join(given)} need{'s' if len(given) == 1 else ''} --html")
        return None
    layout = args.html_layout
    if args.html_window is not None:
        if layout not in (None, "windowed"):
            parser.error(f"--html-window needs --html-layout windowed, not {layout}")
        layout = "windowed"
    layout = layout or DEFAULT_LAYOUT
    if args.html_wrap is not None and layout != "wrapped":
        parser.error(f"--html-wrap needs --html-layout wrapped, not {layout}")
    if args.html_level is not None and args.html_compare != "differences":
        parser.error("--html-level needs --html-compare differences")
    if args.html_highlight is not None and not 0 <= args.html_highlight <= 100:
        parser.error("--html-highlight must be a percentage between 0 and 100")
    start, width = args.html_window or (None, None)
    chosen = {
        "layout": layout,
        "wrap_width": args.html_wrap,
        "window_start": start,
        "window_width": width,
        "rows_shown": args.html_rows,
        "compare": args.html_compare,
        "difference_level": args.html_level,
        "scheme": args.html_scheme,
        "nucleotide_colours": args.html_nt_colours,
        "identity_threshold": (None if args.html_highlight is None
                               else args.html_highlight / 100),
    }
    try:
        return RenderOptions(**{name: value for name, value in chosen.items()
                                if value is not None})
    except ValueError as e:
        parser.error(f"--html options: {e}")
