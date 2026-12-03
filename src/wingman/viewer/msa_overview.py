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
  // The viewer scrolls by dragging only; give it a visible slider as well.
  var slider = document.getElementById("wm-msa-scroll");
  var zoomer = view.g.zoomer;
  function limit() {
    return Math.max(0, data.columns * zoomer.get("columnWidth") - zoomer.get("alignmentWidth"));
  }
  function sync() {
    var max = limit();
    slider.max = String(max);
    slider.value = String(zoomer.get("_alignmentScrollLeft"));
    slider.parentNode.style.display = max > 0 ? "flex" : "none";
  }
  slider.addEventListener("input", function () {
    zoomer.set("_alignmentScrollLeft", Number(slider.value));
  });
  zoomer.on("change:_alignmentScrollLeft change:alignmentWidth change:columnWidth", sync);
  sync();
  window.wmMsa = view;
  document.body.setAttribute("data-wm-ready", String(data.seqs.length));
})();
"""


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
        "height": min(max(len(rows), 1) * 15 + 5, 420),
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
        ".wm-msa-bar{display:flex;gap:8px;align-items:center;padding:4px 8px 8px 8px}"
        ".wm-msa-bar input{flex:1}</style></head><body>"
        '<div id="wm-msa"></div>'
        '<label class="wm-msa-bar">Scroll<input type="range" id="wm-msa-scroll" min="0" '
        'max="0" value="0" step="15"></label>'
        f'<script type="application/json" id="wm-msa-data">{_json_for_script(data)}</script>'
        f"{loader}<script>{_BOOT}</script></body></html>\n")
