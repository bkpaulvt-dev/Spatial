"""Manuscript V8: one figure style for every figure (palette and sizes of the 5 Dec to-do PDF, 'Palette for every figure').
Width 171.7 mm (text width; figures are placed at natural size). Font: Arial if installed, else Liberation Sans (metric-compatible).
Sizes: 7 pt ticks and cell labels, 8 pt axis titles and row names, 9 pt bold panel titles, 10 pt bold panel letters."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import FancyBboxPatch

CM = 1 / 2.54
WIDTH = 17.17 * CM
INK, INK2, GRID = "#0b0b0b", "#4a4a4a", "#e6e6e6"
# method families (NPG); used only for method marks, never in maps
DEEP, STAT, FREE = "#E64B35", "#4DBBD5", "#3C5488"
FREE_TINT = "#B1BBD0"
FAMILY = {"linear_diffusion": FREE, "anisost": FREE, "pca_gmm": FREE,
          "histar": DEEP, "graphst": DEEP, "spagcn": DEEP, "stagate": DEEP, "sedr": DEEP, "spaceflow": DEEP, "ccst": DEEP,
          "spatial_mgcn": DEEP, "deepst": DEEP,
          "banksy_l0.8": STAT, "banksy_l0.2": STAT, "nichepca": STAT, "bass": STAT, "bayesspace": STAT}
FNAME = {FREE: "Training-free baselines", DEEP: "Deep graph encoders", STAT: "Statistical and neighbourhood methods"}
LAB = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "graphst": "GraphST",
       "banksy_l0.8": "BANKSY λ = 0.8", "banksy_l0.2": "BANKSY λ = 0.2", "spagcn": "SpaGCN", "stagate": "STAGATE", "sedr": "SEDR",
       "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST",
       "bass": "BASS", "bayesspace": "BayesSpace", "mender": "MENDER", "cellcharter": "CellCharter"}
# accuracy 0..1: YlGnBu with the light end trimmed (0 = #EDF8B1, 1 = #081D58)
_ylgnbu = plt.get_cmap("YlGnBu")
ACC = LinearSegmentedColormap.from_list("acc", [_ylgnbu(x) for x in [i / 255 * 0.85 + 0.15 for i in range(256)]])
ACC = LinearSegmentedColormap.from_list("acc", ["#EDF8B1", "#C7E9B4", "#7FCDBB", "#41B6C4", "#1D91C0", "#225EA8", "#253494", "#081D58"])
VAR = plt.get_cmap("OrRd")                       # variance 0..0.5
UP, DOWN = "#5E3C99", "#8C510A"                   # signed: purple higher, brown lower
SIGNED = LinearSegmentedColormap.from_list("puor", [DOWN, "#D8B365", "#FFFFFF", "#B2ABD2", UP])
LAYERS = ["#440154", "#443983", "#31688E", "#21918C", "#35B779", "#90D743", "#FDE725"]   # L1..L6, WM (viridis 7 steps)
ERR, OK, NONE = "#8E0152", "#D9D9D9", "#F7F7F7"
NA = "#E6E6E6"
HIGHLIGHT = "#333333"


def setup():
    from matplotlib import font_manager as fm
    fam = [f for f in ("Arial", "Liberation Sans") if any(x.name == f for x in fm.fontManager.ttflist)][:1] + ["DejaVu Sans"]
    plt.rcParams.update({"font.family": fam, "font.size": 7, "axes.labelsize": 8,
                         "axes.titlesize": 9, "axes.titleweight": "bold", "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5,
                         "ytick.major.size": 2.5, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK, "axes.labelcolor": INK,
                         "text.color": INK, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.dpi": 600, "savefig.bbox": "standard", "lines.linewidth": 1.0, "grid.linewidth": 0.25})


def letter(fig, x, y, s):
    fig.text(x, y, s, fontsize=10, fontweight="bold", ha="left", va="top")


def text_on(rgba):
    """White text on dark cells, black on light cells."""
    r, g, b = rgba[:3]
    return "white" if (0.299 * r + 0.587 * g + 0.114 * b) < 0.5 else INK


def box(ax, x0, y0, w, h, label=None, where="right", transform=None, **kw):
    """Highlight: 1 pt dark grey rounded box with an optional 7 pt label."""
    tr = transform or ax.transData
    p = FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.15", fill=False, ec=HIGHLIGHT, lw=1.0,
                       transform=tr, clip_on=False, zorder=10, **kw)
    ax.add_patch(p)
    if label:
        if where == "right":
            ax.text(x0 + w + 0.08, y0 + h / 2, label, ha="left", va="center", fontsize=7, color=HIGHLIGHT, transform=tr, clip_on=False)
        elif where == "below":
            ax.text(x0 + w / 2, y0 - 0.08, label, ha="center", va="top", fontsize=7, color=HIGHLIGHT, transform=tr, clip_on=False)
        elif where == "above":
            ax.text(x0 + w / 2, y0 + h + 0.08, label, ha="center", va="bottom", fontsize=7, color=HIGHLIGHT, transform=tr, clip_on=False)
    return p


def family_bar(ax, ys, methods, x=-0.62, width=0.16, transform=None):
    """Thin family colour bar left of the row names (one rectangle per row)."""
    from matplotlib.patches import Rectangle
    for y, m in zip(ys, methods):
        ax.add_patch(Rectangle((x, y - 0.5), width, 1.0, color=FAMILY[m], lw=0, clip_on=False, transform=transform or ax.transData))
