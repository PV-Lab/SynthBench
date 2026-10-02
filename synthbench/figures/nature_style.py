"""Nature Machine Intelligence house style for synthbench figures.

Wong color-blind-safe palette (Wong, Nature Methods 8:441, 2011) plus
matplotlib rcParams configured for NMI submission:

- Font fallback chain: Arial -> Helvetica -> Liberation Sans
- 7 pt body / 6 pt ticks / 5 pt minor ticks
- pdf.fonttype = 42 (TrueType, editable in Illustrator/Inkscape)
- svg.fonttype = "none" (text stays as <text> elements, not paths)
- Top and right spines hidden by default

Page-width constants follow NMI guidelines (single-column 88 mm, double-column
180 mm, maximum height 225 mm). Use the MM constant to convert millimetres to
inches: figsize=(180 * MM, 100 * MM).
"""
from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Wong color-blind-safe palette
# Reference: Wong B. Points of view: Color blindness. Nat. Methods 8, 441 (2011).
# ---------------------------------------------------------------------------
WONG_BLACK      = "#000000"
WONG_ORANGE     = "#E69F00"
WONG_SKY        = "#56B4E9"   # "sky blue"
WONG_GREEN      = "#009E73"   # "bluish green"
WONG_YELLOW     = "#F0E442"
WONG_BLUE       = "#0072B2"
WONG_VERMILLION = "#D55E00"   # also serves as the "red" channel for warnings
WONG_PURPLE     = "#CC79A7"   # "reddish purple", used as the "pink" channel

# Convenience tuple: ordered as Wong recommends for series with up to 8 levels
WONG_PALETTE = (
    WONG_BLACK, WONG_ORANGE, WONG_SKY, WONG_GREEN,
    WONG_YELLOW, WONG_BLUE, WONG_VERMILLION, WONG_PURPLE,
)

# Five-stage palette used by Figure 1 (per spec: orange/yellow/green/sky/pink)
FIVE_STAGE_PALETTE = (
    WONG_ORANGE, WONG_YELLOW, WONG_GREEN, WONG_SKY, WONG_PURPLE,
)

# Five-branch palette used by Figure 2 taxonomy
FIVE_BRANCH_PALETTE = (
    WONG_BLUE, WONG_SKY, WONG_GREEN, WONG_ORANGE, WONG_PURPLE,
)

# Page-size constants. NMI single-column 88 mm, double-column 180 mm, max
# height 225 mm. MM converts millimetres to inches (matplotlib figsize unit).
MM = 1.0 / 25.4
SINGLE_COL = 88.0
DOUBLE_COL = 180.0
MAX_HEIGHT = 225.0


def setup_style() -> None:
    """Configure matplotlib rcParams for NMI submission figures.

    Call once at the top of each figure script, before creating any figure.
    Idempotent; safe to call multiple times.
    """
    rcParams = {
        # Font
        "font.family":         "sans-serif",
        "font.sans-serif":     ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size":           7.0,
        "axes.labelsize":      7.0,
        "axes.titlesize":      7.5,
        "xtick.labelsize":     6.0,
        "ytick.labelsize":     6.0,
        "legend.fontsize":     6.5,
        "figure.titlesize":    7.5,

        # Ticks: 6 pt major, 5 pt minor
        "xtick.major.size":    3.0,
        "ytick.major.size":    3.0,
        "xtick.minor.size":    1.6,
        "ytick.minor.size":    1.6,
        "xtick.major.width":   0.6,
        "ytick.major.width":   0.6,
        "xtick.minor.width":   0.4,
        "ytick.minor.width":   0.4,
        "xtick.direction":     "out",
        "ytick.direction":     "out",

        # Spines: top and right hidden by default
        "axes.spines.top":     False,
        "axes.spines.right":   False,
        "axes.linewidth":      0.6,

        # Lines and markers
        "lines.linewidth":     1.0,
        "lines.markersize":    3.5,
        "patch.linewidth":     0.5,
        "patch.edgecolor":     "black",

        # PDF / SVG output: editable text
        "pdf.fonttype":        42,        # TrueType (editable)
        "ps.fonttype":         42,
        "svg.fonttype":        "none",    # text stays as <text> elements

        # Saving
        "savefig.dpi":         600,        # PNG render dpi
        "savefig.bbox":        "tight",
        "savefig.pad_inches":  0.02,
        "figure.dpi":          120,        # screen / preview dpi

        # Grid
        "grid.linewidth":      0.4,
        "grid.alpha":          0.3,

        # Legend
        "legend.frameon":      False,
        "legend.handlelength": 1.2,
        "legend.borderpad":    0.3,
        "legend.columnspacing": 1.2,
    }
    mpl.rcParams.update(rcParams)
