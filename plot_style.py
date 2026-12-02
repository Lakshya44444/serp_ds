"""
One plotting style for every figure of the manuscript.

Journal of Earth System Science: two-column width 17.5 cm, Helvetica-type labels
of at least 8 pt and lines of at least 0.5 pt. Liberation Sans is metrically
identical to Arial/Helvetica.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WIDE = 17.5 / 2.54          # inches, two-column figure
DPI = 300
SERP_CMAP = "viridis"        # serpentinization colour scale, used everywhere
STAGE_COL = {"Partial": "#dbe4f0", "Transitional": "#f6e7da", "Advanced": "#dcecd9"}
BASIS_COL = {"measured": "#1b9e77", "LOI": "#d95f02", "predicted": "#7570b3"}
REF_LINE = dict(color="k", ls="--", lw=0.8)


def apply():
    plt.rcParams.update({
        "font.family": "Liberation Sans",
        "font.size": 8,
        "axes.titlesize": 8.5,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelsize": 8,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7,
        "legend.frameon": False,
        "axes.linewidth": 0.6,
        "lines.linewidth": 1.0,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
    })


def study_colours(studies):
    """Fixed colour per study, so a study has the same colour in every panel."""
    cmap = plt.get_cmap("tab20")
    return {s: cmap(i % 20) for i, s in enumerate(sorted(studies))}
