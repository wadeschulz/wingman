# SPDX-License-Identifier: GPL-3.0-or-later
"""An overview of the protein alignment in the BioJS MSAViewer (SPEC.md section 5).

Optional. The MSAViewer shows one character per column, so it complements the
codon view and cannot replace it. ``overview_document`` is a pure function that
returns a whole HTML page for an iframe: the viewer needs JavaScript, which
``st.html`` strips. The page loads the vendored bundle
(``app/static/msa/msa.js``, ``@jlab-contrib/msa`` 1.1.2) and nothing else.
"""

from __future__ import annotations

import json
from html import escape

from wingman.align import CodonAlignment
from wingman.viewer import colors

SCHEME_NAME = "wingman"
MAX_NAME = 28  # characters of the row label that fit the label column
ROW_HEIGHT = 15  # pixels, the viewer's default
MAX_ALIGNMENT_HEIGHT = 420  # pixels of sequence rows (27 rows fit) before the viewer scrolls
LOGO_CHROME = 245  # pixels around the rows: logo, conservation bars, ruler, slider
PLAIN_CHROME = 125  # the same without the logo


def sequences(alignment: CodonAlignment) -> list[dict[str, str]]:
    """``{name, id, seq}`` for each row, in display order.

    Built directly rather than through the viewer's FASTA parser, which splits
    headers on spaces and ``|``. ``seq`` is the aligned protein in display
    characters with ``-`` gaps; ``id`` is the row number, since the viewer
    treats it as a sort key.
    """
    return [{"name": row.label, "id": str(index + 1), "seq": row.protein_aligned}
            for index, row in enumerate(alignment.rows)]


def scheme_colours(scheme: str) -> dict[str, str]:
    """Residue to background colour for the viewer's static scheme; empty for ``none``."""
    return {aa: background for aa, (background, _) in colors.residue_colours(scheme).items()}


def _json_for_script(value: object) -> str:
    """JSON that is safe inside a ``<script>`` element (no ``</``, ``<!--`` or U+2028/9)."""
    return (json.dumps(value, ensure_ascii=True, separators=(",", ":"))
            .replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026"))


_BOOT = """
(function () {
  var data = JSON.parse(document.getElementById("wm-msa-data").textContent);
  var root = document.getElementById("wm-msa");
  if (typeof msa === "undefined") {
    root.textContent = "The alignment overview could not load its viewer script.";
    return;
  }
  var view = msa({
    el: root,
    seqs: data.seqs,
    vis: {conserv: true, seqlogo: data.logo, overviewbox: false, labelId: false,
          metacell: false, leftHeader: true},
    conf: {dropImport: false, registerMouseHover: false, bootstrapMenu: false},
    zoomer: {alignmentHeight: data.height, labelNameLength: data.labelWidth,
             labelFontsize: 12, autoResize: true},
    colorscheme: {scheme: "taylor"}
  });
  if (data.colours) {
    view.g.colorscheme.addStaticScheme(data.scheme, data.colours);
    view.g.colorscheme.set("scheme", data.scheme);
  } else {
    view.g.colorscheme.set("colorBackground", false);
  }
  view.render();
  // The viewer scrolls by dragging only; give it visible sliders as well: one along the
  // columns, and one down the rows when there are more than fit.
  var zoomer = view.g.zoomer;
  function bind(id, attribute, limit) {
    var slider = document.getElementById(id);
    function sync() {
      var max = limit();
      slider.max = String(max);
      slider.value = String(zoomer.get(attribute));
      slider.parentNode.style.display = max > 0 ? "flex" : "none";
    }
    slider.addEventListener("input", function () {
      zoomer.set(attribute, Number(slider.value));
    });
    zoomer.on("change:" + attribute + " change:alignmentWidth change:alignmentHeight " +
              "change:columnWidth change:rowHeight", sync);
    sync();
  }
  bind("wm-msa-scroll", "_alignmentScrollLeft", function () {
    return Math.max(0, data.columns * zoomer.get("columnWidth") - zoomer.get("alignmentWidth"));
  });
  bind("wm-msa-rows", "_alignmentScrollTop", function () {
    return Math.max(0, data.seqs.length * zoomer.get("rowHeight") - zoomer.get("alignmentHeight"));
  });
  window.wmMsa = view;
  document.body.setAttribute("data-wm-ready", String(data.seqs.length));
})();
"""


def alignment_height(n_rows: int) -> int:
    """Pixels the viewer gives the sequence rows; the Rows slider reaches the ones below."""
    return min(max(n_rows, 1) * ROW_HEIGHT + 5, MAX_ALIGNMENT_HEIGHT)


def page_height(n_rows: int, logo: bool = True) -> int:
    """Pixels the whole page needs: the height to give its iframe."""
    return alignment_height(n_rows) + (LOGO_CHROME if logo else PLAIN_CHROME)


def overview_document(alignment: CodonAlignment, *, script_src: str | None = None,
                      script_text: str | None = None, scheme: str = "clustal",
                      logo: bool = True) -> str:
    """A standalone HTML page showing the protein alignment in the MSAViewer.

    Give either ``script_src`` (a URL of the vendored ``msa.js``, e.g.
    ``/app/static/msa/msa.js`` under Streamlit static serving) or ``script_text``
    (the file's contents, inlined; the page then needs nothing else). Rows, order
    and names are those of the codon view.
    """
    if (script_src is None) == (script_text is None):
        raise ValueError("give exactly one of script_src or script_text")
    rows = sequences(alignment)
    colours = scheme_colours(scheme)
    data = {
        "seqs": rows,
        "scheme": SCHEME_NAME,
        "colours": colours or None,
        "logo": bool(logo),
        "columns": alignment.n_columns,
        "height": alignment_height(len(rows)),
        "labelWidth": 8 * min(max((len(r["name"]) for r in rows), default=10), MAX_NAME) + 16,
    }
    if script_text is not None:
        # A bundle cannot contain "</script" unescaped; guard anyway.
        loader = "<script>" + script_text.replace("</script", "<\\/script") + "</script>"
    else:
        loader = f'<script src="{escape(script_src, quote=True)}"></script>'
    return (
        '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">'
        "<title>Alignment overview</title>"
        f"<style>html,body{{margin:0;padding:0;background:{colors.PANEL_BACKGROUND};"
        f"color:{colors.PANEL_TEXT};font-family:system-ui,-apple-system,'Segoe UI',sans-serif;"
        "font-size:13px}#wm-msa{padding:6px 8px 0 8px}"
        ".wm-msa-bar{display:flex;gap:24px;padding:4px 8px 8px 8px}"
        ".wm-msa-bar label{display:flex;gap:8px;align-items:center;flex:3}"
        ".wm-msa-bar label+label{flex:1}"
        ".wm-msa-bar input{flex:1}</style></head><body>"
        '<div id="wm-msa"></div>'
        '<div class="wm-msa-bar">'
        '<label>Columns<input type="range" id="wm-msa-scroll" min="0" max="0" value="0" '
        f'step="{ROW_HEIGHT}"></label>'
        '<label>Rows<input type="range" id="wm-msa-rows" min="0" max="0" value="0" '
        f'step="{ROW_HEIGHT}"></label></div>'
        f'<script type="application/json" id="wm-msa-data">{_json_for_script(data)}</script>'
        f"{loader}<script>{_BOOT}</script></body></html>\n")
