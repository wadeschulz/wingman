"""CodonAlignment -> HTML for the codon detail viewer (SPEC.md section 5).

``render()`` is a pure function. Its output has inline CSS, no JavaScript, and
only ``wm-`` prefixed classes, so it can be shown with ``st.html`` or written
to a file. Every interpolated value goes through ``html.escape``.
"""

from __future__ import annotations

from dataclasses import dataclass
from html import escape

from wingman.align import CodonAlignment
from wingman.align.stats import IDENTICAL, SYNONYMOUS
from wingman.align.translate import AlignedRow
from wingman.viewer import colors

LAYOUTS = ("scroll", "wrapped", "windowed")
ROWS_SHOWN = ("both", "aa", "nt")
COMPARE = ("all", "differences")
DIFFERENCE_LEVELS = ("aa", "codon")

MAX_SCROLL_CELLS = 50_000  # codon cells; above this the default layout is windowed
WRAP_WIDTH = 30  # codons per block in the wrapped layout
WINDOW_WIDTH = 150  # codons, the default window
TICK = 10  # ruler tick spacing in codons
MATCH = "."  # a residue or base that matches the reference, in differences mode
BAR_STEPS = 10

AMINO_ACIDS = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu",
    "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe",
    "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
    "U": "Sec", "*": "stop", "X": "unknown",
}
NOTES = (
    ("Proteins are aligned and the codons are threaded back on; the terminal stop codon is "
    "not shown."),
    ("Greyed columns are unreliable: mostly gaps, or no similarity to the reference nearby. "
    "Outside conserved domains, columns between distant orthologs are not statements of "
    "homology."),
    ("Each species contributes the transcript its source marks as canonical. These can "
    "differ in exon content, so a large insertion or deletion may be an isoform difference "
    "rather than a difference between the genes."),
)


@dataclass(frozen=True)
class RenderOptions:
    layout: str | None = None  # None: scroll up to MAX_SCROLL_CELLS codon cells, else windowed
    rows_shown: str = "both"  # nucleotides and amino acids, amino acids only, nucleotides only
    compare: str = "all"  # or "differences": matches to the reference shown as dots
    difference_level: str = "aa"  # what counts as a match: same amino acid, or same codon
    scheme: str = "clustal"  # amino-acid colours: one of colors.SCHEMES
    nucleotide_colours: bool = False
    identity_threshold: float | None = None  # 0-1; highlight reliable columns at or above it
    window_start: int = 1  # first column of the windowed layout, 1-based
    window_width: int = WINDOW_WIDTH
    wrap_width: int = WRAP_WIDTH
    header: bool = True  # the summary, pairwise statistics and warnings above the alignment
    notes: bool = True  # the legend and reading notes below it

    def __post_init__(self) -> None:
        for name, value, allowed in (
            ("layout", self.layout, (None, *LAYOUTS)),
            ("rows_shown", self.rows_shown, ROWS_SHOWN),
            ("compare", self.compare, COMPARE),
            ("difference_level", self.difference_level, DIFFERENCE_LEVELS),
            ("scheme", self.scheme, colors.SCHEMES),
        ):
            if value not in allowed:
                raise ValueError(f"{name} must be one of {allowed}, not {value!r}")
        if self.identity_threshold is not None and not 0 <= self.identity_threshold <= 1:
            raise ValueError("identity_threshold must be between 0 and 1")
        if self.window_width < 1 or self.wrap_width < 1:
            raise ValueError("window_width and wrap_width must be at least 1")


def choose_layout(alignment: CodonAlignment, options: RenderOptions) -> str:
    """The requested layout, or the default for the alignment's size."""
    if options.layout is not None:
        return options.layout
    cells = len(alignment.rows) * alignment.n_columns
    return "scroll" if cells <= MAX_SCROLL_CELLS else "windowed"


def column_ranges(alignment: CodonAlignment, options: RenderOptions) -> list[range]:
    """The 0-based column ranges of the blocks that ``render`` draws, in order."""
    n = alignment.n_columns
    layout = choose_layout(alignment, options)
    if layout == "wrapped":
        return [range(start, min(start + options.wrap_width, n))
                for start in range(0, n, options.wrap_width)]
    if layout == "windowed":
        start = min(max(options.window_start, 1), max(n, 1)) - 1
        return [range(start, min(start + options.window_width, n))]
    return [range(n)]


# ------------------------------------------------------------------------------- CSS


def _css(options: RenderOptions, name_width: int) -> str:
    c = colors
    cell_width, cell_gap = ("1ch", "0") if options.rows_shown == "aa" else ("3ch", "0.6ch")
    rules = [
        (f".wm-view{{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,"
        f"'DejaVu Sans Mono','Liberation Mono',monospace;font-size:13px;line-height:1.3;"
        f"color:{c.PANEL_TEXT};background:{c.PANEL_BACKGROUND};padding:10px 12px;"
        f"border:1px solid {c.RULE};border-radius:4px;text-align:left}}"),
        (f".wm-head,.wm-notes{{font-family:system-ui,-apple-system,'Segoe UI',sans-serif;"
        f"font-size:12.5px;color:{c.PANEL_TEXT};margin:0 0 8px 0}}"),
        f".wm-notes{{margin:8px 0 0 0;color:{c.MUTED_TEXT}}}",
        ".wm-head p,.wm-notes p{margin:2px 0}",
        ".wm-warn{font-weight:600}",
        ".wm-scroll{overflow-x:auto;padding-bottom:4px}",
        ".wm-block{width:max-content;margin:0 0 14px 0}",
        ".wm-row{display:flex;white-space:nowrap;margin:0 0 3px 0}",
        (f".wm-name{{flex:0 0 auto;box-sizing:content-box;width:{name_width}ch;"
        f"position:sticky;left:0;z-index:1;overflow:hidden;text-overflow:ellipsis;"
        f"background:{c.PANEL_BACKGROUND};color:{c.PANEL_TEXT};padding-right:1ch;"
        f"margin-right:1ch;border-right:1px solid {c.RULE}}}"),
        ".wm-ref .wm-name{font-weight:700}",
        f".wm-meta .wm-name,.wm-tick{{color:{c.MUTED_TEXT}}}",
        (f".wm-badge{{font-size:10px;font-weight:700;border:1px solid {c.PANEL_TEXT};"
        f"border-radius:3px;padding:0 3px;margin-left:0.6ch;cursor:help}}"),
        (f".wm-c{{display:inline-block;flex:0 0 auto;width:{cell_width};"
        f"margin-right:{cell_gap};text-align:center;vertical-align:top}}"),
        ".wm-n,.wm-a{display:block}",
        ".wm-tick{text-align:left;overflow:visible;font-size:11px}",
        ".wm-u{opacity:0.4}",
        f".wm-h{{background:{c.HIGHLIGHT};box-shadow:0 2px 0 {c.HIGHLIGHT_EDGE}}}",
        f".wm-rstop{{background:{c.STOP[0]};color:{c.STOP[1]};font-weight:700}}",
        f".wm-rU,.wm-rX{{background:{c.PLACEHOLDER[0]};color:{c.PLACEHOLDER[1]}}}",
        f".wm-bar{{display:block;margin-top:auto;background:{c.BAR}}}",
        ".wm-ident .wm-c{display:inline-flex;height:14px}",
        ".wm-ident .wm-bar{width:100%}",
    ]
    rules += [f".wm-b{step}{{height:{round(14 * step / BAR_STEPS, 1)}px}}"
              for step in range(BAR_STEPS + 1)]
    rules += [f".wm-r{aa}{{background:{background};color:{text}}}"
              for aa, (background, text) in colors.residue_colours(options.scheme).items()]
    if options.nucleotide_colours:
        rules += [f".wm-n{base}{{color:{colour};font-weight:600;font-style:normal}}"
                  for base, colour in colors.NUCLEOTIDES.items()]
    return "<style>" + "".join(rules) + "</style>"


# ----------------------------------------------------------------------------- cells


def _residue_class(aa: str) -> str:
    return "wm-rstop" if aa == "*" else f"wm-r{aa}" if aa.isalnum() else ""


def _nucleotides(codon: str, coloured: bool) -> str:
    if not coloured:
        return escape(codon)
    return "".join(f'<i class="wm-n{escape(base)}">{escape(base)}</i>' if base in "ACGT"
                   else escape(base) for base in codon)


def _amino_acid_name(aa: str) -> str:
    name = AMINO_ACIDS.get(aa)
    return f"{name} ({aa})" if name and aa != "*" else name or aa


class _Renderer:
    def __init__(self, alignment: CodonAlignment, options: RenderOptions) -> None:
        self.alignment = alignment
        self.options = options
        stats = alignment.columns
        n = alignment.n_columns
        threshold = options.identity_threshold
        # Per column: the extra classes every cell in it carries.
        self.column_class = [
            (" wm-u" if not stats.reliable[i] else
             " wm-h" if threshold is not None and stats.identity[i] >= threshold else "")
            for i in range(n)]
        window = alignment.pairwise.identity_window if alignment.pairwise else ()
        self.bar = window if len(window) == n else stats.identity
        self.bar_label = "identity (10-codon window)" if self.bar is window else "identity"
        self.name_width = max([len(self._name(row)) + self._badge_width(row)
                               for row in alignment.rows] + [len(self.bar_label), 9])

    # -- names

    @staticmethod
    def _name(row: AlignedRow) -> str:
        return row.label

    @staticmethod
    def _badge_width(row: AlignedRow) -> int:
        return 4 if row.record.flags else 0

    def _name_cell(self, row: AlignedRow) -> str:
        record = row.record
        title = (f"{record.seq_id} | gene {record.mapping.gene_curie} | transcript "
                 f"{record.choice.transcript_id} | genetic code {record.analysis.genetic_code}"
                 + (" | reference" if row.is_reference else ""))
        badge = ""
        if record.flags:
            flags = ", ".join(str(flag) for flag in record.flags)
            badge = f'<span class="wm-badge" title="{escape(f"QC flags: {flags}")}">QC</span>'
        return (f'<span class="wm-name" title="{escape(title)}">{escape(self._name(row))}'
                f'{badge}</span>')

    @staticmethod
    def _meta_name(label: str) -> str:
        return f'<span class="wm-name">{escape(label)}</span>'

    # -- rows

    def _sequence_row(self, index: int, row: AlignedRow, columns: range) -> str:
        options = self.options
        show_nt = options.rows_shown != "aa"
        show_aa = options.rows_shown != "nt"
        record = row.record
        prefix = escape(f"{row.label} | {record.mapping.gene_curie} | "
                        f"{record.choice.transcript_id} | ")
        classes = self.alignment.columns.codon_class
        row_class = classes[index] if (options.compare == "differences"
                                       and not row.is_reference and classes) else None
        matching = ((IDENTICAL,) if options.difference_level == "codon"
                    else (IDENTICAL, SYNONYMOUS))
        parts = []
        for i in columns:
            cell = row.cells[i]
            if cell.is_gap:
                title = f"{prefix}gap | column {i + 1}"
                codon, aa, aa_class = "---", "-", ""
            else:
                title = (f"{prefix}{escape(_amino_acid_name(cell.aa_display))} | "
                         f"{escape(cell.codon)} | column {i + 1} | codon {cell.pos}")
                if row_class is not None and row_class[i] in matching:
                    codon, aa, aa_class = MATCH * 3, MATCH, ""
                else:
                    codon = _nucleotides(cell.codon, options.nucleotide_colours)
                    aa = escape(cell.aa_display)
                    aa_class = _residue_class(cell.aa_display)
            lines = (f'<span class="wm-n">{codon}</span>' if show_nt else "") + (
                f'<span class="wm-a{" " + aa_class if aa_class else ""}">{aa}</span>'
                if show_aa else "")
            parts.append(f'<span class="wm-c{self.column_class[i]}" title="{title}">'
                         f'{lines}</span>')
        row_classes = "wm-row wm-seq" + (" wm-ref" if row.is_reference else "")
        return (f'<div class="{row_classes}" data-seq="{escape(row.seq_id)}">'
                f'{self._name_cell(row)}{"".join(parts)}</div>')

    def _ruler(self, columns: range) -> str:
        cells = "".join(
            f'<span class="wm-c wm-tick">{i + 1}</span>' if (i + 1) % TICK == 0 or i == 0
            else '<span class="wm-c"></span>' for i in columns)
        return f'<div class="wm-row wm-meta wm-ruler">{self._meta_name("codon")}{cells}</div>'

    def _consensus(self, columns: range) -> str:
        consensus = self.alignment.columns.consensus
        cells = "".join(
            f'<span class="wm-c{self.column_class[i]}"><span class="wm-a '
            f'{_residue_class(consensus[i])}">{escape(consensus[i])}</span></span>'
            for i in columns)
        return (f'<div class="wm-row wm-meta wm-cons">{self._meta_name("consensus")}'
                f'{cells}</div>')

    def _identity(self, columns: range) -> str:
        stats = self.alignment.columns
        cells = []
        for i in columns:
            step = round(self.bar[i] * BAR_STEPS)
            title = escape(f"column {i + 1} | {self.bar_label} {self.bar[i]:.0%} | "
                           f"occupancy {stats.occupancy[i]:.0%}"
                           + ("" if stats.reliable[i] else " | unreliable"))
            cells.append(f'<span class="wm-c{self.column_class[i]}" title="{title}">'
                         f'<span class="wm-bar wm-b{step}"></span></span>')
        return (f'<div class="wm-row wm-meta wm-ident">{self._meta_name(self.bar_label)}'
                f'{"".join(cells)}</div>')

    def block(self, columns: range) -> str:
        rows = [self._ruler(columns)]
        rows += [self._sequence_row(index, row, columns)
                 for index, row in enumerate(self.alignment.rows)]
        if self.options.rows_shown != "nt":
            rows.append(self._consensus(columns))
        rows.append(self._identity(columns))
        return (f'<div class="wm-block" data-start="{columns.start + 1}" '
                f'data-end="{columns.stop}">{"".join(rows)}</div>')

    # -- surroundings

    def header(self, layout: str, ranges: list[range]) -> str:
        alignment = self.alignment
        mode = "Multiple alignment" if alignment.mode == "msa" else "Pairwise alignment"
        lines = [(f"{mode}: {len(alignment.rows)} sequences, {alignment.n_columns} codon "
                 f"columns. {alignment.aligner}.")]
        stats = alignment.pairwise
        if stats is not None:
            lines.append(
                f"Identity {stats.identity_pct:.1f}% ({stats.identical}/{stats.length}); "
                f"{stats.identity_aligned_pct:.1f}% over the {stats.aligned} aligned columns. "
                f"Similarity {stats.similarity_pct:.1f}%. Gaps {stats.gaps} in "
                f"{stats.gap_openings} openings. Score {stats.score:g}. Coverage "
                f"{stats.coverage_a:.0%} of A, {stats.coverage_b:.0%} of B.")
        if layout == "windowed" and ranges and alignment.n_columns:
            lines.append(f"Showing columns {ranges[0].start + 1}-{ranges[0].stop} of "
                         f"{alignment.n_columns}.")
        out = [f"<p>{escape(line)}</p>" for line in lines]
        out += [f'<p class="wm-warn">Warning: {escape(warning)}</p>'
                for warning in alignment.warnings]
        out += [f"<p>Not aligned: {escape(seq_id)} ({escape(reason)})</p>"
                for seq_id, reason in alignment.excluded]
        return f'<div class="wm-head">{"".join(out)}</div>'

    def notes(self) -> str:
        options = self.options
        reference = self.alignment.reference
        lines = []
        if reference is not None:
            lines.append(f"Reference: {reference.label} ({reference.seq_id}), in bold.")
        if options.compare == "differences":
            what = "codon" if options.difference_level == "codon" else "amino acid"
            lines.append(f"A dot is the same {what} as the reference; dashes are gaps.")
        if options.identity_threshold is not None:
            lines.append(f"Highlighted columns have identity of at least "
                         f"{options.identity_threshold:.0%}.")
        lines += NOTES
        return ('<div class="wm-notes">' + "".join(f"<p>{escape(line)}</p>" for line in lines)
                + "</div>")


def render(alignment: CodonAlignment, options: RenderOptions | None = None) -> str:
    """The alignment as an HTML fragment: a ``<style>`` element and one ``div.wm-view``."""
    options = options or RenderOptions()
    if not alignment.rows:
        return (_css(options, 9) + '<div class="wm-view"><div class="wm-head">'
                "<p>No sequences to show.</p></div></div>")
    renderer = _Renderer(alignment, options)
    layout = choose_layout(alignment, options)
    ranges = column_ranges(alignment, options)
    parts = [_css(options, renderer.name_width),
             f'<div class="wm-view wm-layout-{layout}" data-layout="{layout}">']
    if options.header:
        parts.append(renderer.header(layout, ranges))
    parts.append('<div class="wm-scroll">')
    parts += [renderer.block(columns) for columns in ranges]
    parts.append("</div>")
    if options.notes:
        parts.append(renderer.notes())
    parts.append("</div>")
    return "".join(parts)


def render_document(alignment: CodonAlignment, options: RenderOptions | None = None,
                    title: str = "wingman alignment") -> str:
    """A standalone HTML page: the whole alignment, in the wrapped layout by default."""
    options = options or RenderOptions(layout="wrapped")
    return (
        '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width, initial-scale=1">'
        f"<title>{escape(title)}</title>"
        "<style>body{margin:16px;background:#ffffff;color:#1a1a1a;"
        "font-family:system-ui,-apple-system,'Segoe UI',sans-serif}"
        "h1{font-size:18px;margin:0 0 10px 0}"
        "@media print{.wm-view{border:none;padding:0}.wm-block{break-inside:avoid}}"
        "</style></head><body>"
        f"<h1>{escape(title)}</h1>{render(alignment, options)}</body></html>\n")
