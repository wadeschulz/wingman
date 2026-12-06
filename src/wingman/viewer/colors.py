# SPDX-License-Identifier: GPL-3.0-or-later
"""Colour schemes for the codon viewer (SPEC.md section 5).

A scheme maps a residue to a background colour; the text colour is chosen for
contrast. All colours are fixed hex values on a light panel, so the view reads
the same in light and dark page themes.
"""

from __future__ import annotations

SCHEMES = ("clustal", "hydrophobicity", "colorblind", "none")

PANEL_BACKGROUND = "#ffffff"
PANEL_TEXT = "#1a1a1a"
MUTED_TEXT = "#6b6b6b"
RULE = "#d0d0d0"
HIGHLIGHT = "#ffe9a8"  # columns at or above the identity threshold
HIGHLIGHT_EDGE = "#b87a00"  # underline of a highlighted cell, visible under coloured residues
BAR = "#5b6b7a"  # identity bar
STOP = ("#222222", "#ffffff")  # an internal stop, in every scheme
PLACEHOLDER = ("#e4e4e4", "#1a1a1a")  # U and X, in every scheme

# Residue groups shared by the two categorical schemes.
GROUPS: dict[str, str] = {
    "hydrophobic": "AILMFWV",
    "positive": "KR",
    "negative": "DE",
    "polar": "NQST",
    "cysteine": "C",
    "glycine": "G",
    "proline": "P",
    "aromatic": "HY",
}

# The Clustal X colours, applied by residue group without its conservation rules.
CLUSTAL: dict[str, str] = {
    "hydrophobic": "#80a0f0",
    "positive": "#f01505",
    "negative": "#c048c0",
    "polar": "#15c015",
    "cysteine": "#f08080",
    "glycine": "#f09048",
    "proline": "#c0c000",
    "aromatic": "#15a4a4",
}

# The Okabe-Ito palette, which stays distinguishable with colour-vision deficiency.
COLORBLIND: dict[str, str] = {
    "hydrophobic": "#0072b2",
    "positive": "#d55e00",
    "negative": "#cc79a7",
    "polar": "#009e73",
    "cysteine": "#f0e442",
    "glycine": "#e69f00",
    "proline": "#999999",
    "aromatic": "#56b4e9",
}

# Kyte-Doolittle hydropathy.
HYDROPATHY: dict[str, float] = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
    "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
    "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
HYDROPHOBIC_END = (214, 96, 77)  # red: most hydrophobic
HYDROPHILIC_END = (67, 147, 195)  # blue: most hydrophilic

# Text colours for the optional nucleotide colouring (Okabe-Ito, darkened for contrast).
NUCLEOTIDES: dict[str, str] = {"A": "#00795a", "C": "#005f94", "G": "#946500", "T": "#b34e00"}


def _rgb(colour: str) -> tuple[int, int, int]:
    return int(colour[1:3], 16), int(colour[3:5], 16), int(colour[5:7], 16)


def _hex(rgb: tuple[float, float, float]) -> str:
    return "#" + "".join(f"{round(channel):02x}" for channel in rgb)


def luminance(colour: str) -> float:
    """WCAG relative luminance of a ``#rrggbb`` colour."""
    def channel(value: int) -> float:
        c = value / 255
        return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4
    r, g, b = (channel(v) for v in _rgb(colour))
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast(a: str, b: str) -> float:
    """WCAG contrast ratio of two colours."""
    high, low = sorted((luminance(a), luminance(b)), reverse=True)
    return (high + 0.05) / (low + 0.05)


def text_on(background: str) -> str:
    """Black or white, whichever contrasts more with ``background``."""
    return max(("#000000", "#ffffff"), key=lambda text: contrast(background, text))


def _hydropathy_colour(value: float) -> str:
    """White at 0, shading to red at +4.5 and to blue at -4.5."""
    end = HYDROPHOBIC_END if value > 0 else HYDROPHILIC_END
    weight = min(abs(value) / 4.5, 1.0)
    return _hex(tuple(255 + (channel - 255) * weight for channel in end))


def residue_colours(scheme: str) -> dict[str, tuple[str, str]]:
    """``residue -> (background, text)`` for a scheme; empty for ``none``."""
    if scheme not in SCHEMES:
        raise ValueError(f"scheme must be one of {SCHEMES}, not {scheme!r}")
    if scheme == "none":
        return {}
    if scheme == "hydrophobicity":
        backgrounds = {aa: _hydropathy_colour(value) for aa, value in HYDROPATHY.items()}
    else:
        palette = CLUSTAL if scheme == "clustal" else COLORBLIND
        backgrounds = {aa: palette[group] for group, residues in GROUPS.items()
                       for aa in residues}
    return {aa: (background, text_on(background)) for aa, background in backgrounds.items()}
