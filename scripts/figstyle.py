# V10 copy of scripts/figstyle_v9.py: only the widths change (WIDTH_MM 172, COL_MM 84); V9 figures keep figstyle_v9.
"""V11 copy of figstyle_v10.py (unchanged settings). Manuscript V9: one figure style for every figure, per the style spec of the V8 to-do PDF ("Style for every figure").

- Font: real Arial (Microsoft core fonts, registered from /mnt/disk/bikashkumar/SpatialBench/fonts), embedded as TrueType (pdf.fonttype 42).
  There is no fallback: setup() fails if Arial is missing, so no figure is silently built in another font.
- Width: main figures are built at the template text width, 185.0 mm (526.4 pt, measured), and included with no scaling.
- Sizes at print size: 8 pt labels, ticks, cell values and keys; 9 pt bold panel titles; 10 pt bold panel letters; 7 pt is the floor.
- Lines: axes 0.5 pt, grid 0.25 pt #E6E6E6, data 1 pt.
- Colours: method families (NPG) only for method marks; PuOr for signed values; YlGnBu for ARI 0..1; OrRd for variance 0..0.5;
  Purples 0..0.6 for rank probability; viridis 7 steps for DLPFC layers; Tol muted for CCF regions with HY #66CCAA, cm #DCEFF8,
  mfbs #B784C7; error maps #8E0152 / #D9D9D9 / #F7F7F7; missing #E6E6E6 with "n.a.".
- Highlight: one style everywhere (to-do F2-N3): 1.2 pt black rounded box (0.5 mm radius) with a 0.5 pt white inner line, and an
  8 pt label 1 mm outside the box.
- save(): 1 mm white margin on all sides (bbox tight, pad 1 mm); warns if the file is wider than the target width.
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import FancyBboxPatch, Rectangle

FONTDIR = "/mnt/disk/bikashkumar/SpatialBench/fonts"
MM = 1 / 25.4                     # inches per mm
CM = 1 / 2.54
WIDTH_MM = 172.0                  # V10: figures 172 mm wide (co-author, 11 Dec), placed at natural size in the 185 mm text width
WIDTH = WIDTH_MM * MM
COL_MM = 84.0                     # V10: one column
PT_LABEL, PT_TITLE, PT_LETTER, PT_MIN = 8, 9, 10, 7

INK, INK2, GRID = "#000000", "#333333", "#E6E6E6"
DEEP, STAT, FREE = "#E64B35", "#4DBBD5", "#3C5488"
FAMILY = {"linear_diffusion": FREE, "anisost": FREE, "pca_gmm": FREE,
          "histar": DEEP, "graphst": DEEP, "spagcn": DEEP, "stagate": DEEP, "sedr": DEEP, "spaceflow": DEEP, "ccst": DEEP,
          "spatial_mgcn": DEEP, "deepst": DEEP, "histar_official": DEEP,
          "banksy_l0.8": STAT, "banksy_l0.2": STAT, "nichepca": STAT, "bass": STAT, "bayesspace": STAT,
          "mender": STAT, "cellcharter": STAT, "spatialpca": STAT, "precast": STAT, "drsc": STAT}
FNAME = {DEEP: "Deep graph encoders", STAT: "Statistical and neighbourhood", FREE: "Training-free baselines"}
LAB = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "graphst": "GraphST",
       "banksy_l0.8": "BANKSY λ = 0.8", "banksy_l0.2": "BANKSY λ = 0.2", "spagcn": "SpaGCN", "stagate": "STAGATE", "sedr": "SEDR",
       "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST",
       "bass": "BASS", "bayesspace": "BayesSpace", "mender": "MENDER", "cellcharter": "CellCharter", "spatialpca": "SpatialPCA",
       "precast": "PRECAST", "drsc": "DR-SC", "histar_official": "HiSTaR (official)"}

UP, DOWN, CENTRE = "#5E3C99", "#8C510A", "#FFFFFF"
SIGNED = LinearSegmentedColormap.from_list("puor", [DOWN, "#D8B365", CENTRE, "#B2ABD2", UP])
ACC = LinearSegmentedColormap.from_list("acc", ["#EDF8B1", "#C7E9B4", "#7FCDBB", "#41B6C4", "#1D91C0", "#225EA8", "#253494", "#081D58"])
VAR = plt.get_cmap("OrRd")
PROB = LinearSegmentedColormap.from_list("prob", ["#F2F0F7", "#DADAEB", "#BCBDDC", "#9E9AC8", "#807DBA", "#6A51A3", "#54278F"])
LAYERS = ["#440154", "#443983", "#31688E", "#21918C", "#35B779", "#90D743", "#FDE725"]   # L1..L6, WM
CCF = {"Isocortex": "#332288", "OLF": "#882255", "HPF": "#88CCEE", "CTXsp": "#117733", "STR": "#999933", "PAL": "#DDCC77",
       "TH": "#CC6677", "HY": "#66CCAA", "MB": "#AA4499", "cm": "#DCEFF8", "lfbs": "#F8E2B2", "mfbs": "#B784C7", "VL": "#44AA99"}
ERR, OK, NONE = "#8E0152", "#D9D9D9", "#F7F7F7"
NA = "#E6E6E6"
HL = "#000000"


def setup():
    from matplotlib import font_manager as fm
    for f in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
        p = os.path.join(FONTDIR, f)
        if os.path.exists(p):
            fm.fontManager.addfont(p)
    if not fm.findfont("Arial", fallback_to_default=False).endswith("arial.ttf"):
        raise RuntimeError("Arial not found in " + FONTDIR)
    plt.rcParams.update({
        "font.family": ["Arial"], "font.size": PT_LABEL, "axes.labelsize": PT_LABEL, "axes.titlesize": PT_TITLE, "axes.titleweight": "bold",
        "xtick.labelsize": PT_LABEL, "ytick.labelsize": PT_LABEL, "legend.fontsize": PT_LABEL, "legend.title_fontsize": PT_LABEL,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK,
        "axes.labelcolor": INK, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
        "grid.linewidth": 0.25, "grid.color": GRID, "lines.linewidth": 1.0, "patch.linewidth": 0.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "axes.unicode_minus": True,
        "savefig.dpi": 600, "legend.frameon": False,
        "image.composite_image": False})   # pasted map images after rasterized points were mis-scaled in the PDF (Figure 1 helper)


def figure(height_mm, width_mm=WIDTH_MM):
    return plt.figure(figsize=(width_mm * MM, height_mm * MM))


def letter(fig, x_mm, y_mm, s):
    """Panel letter, 10 pt bold, top-left corner at (x_mm, y_mm) measured from the figure's top-left corner."""
    W, H = fig.get_size_inches() / MM
    fig.text(x_mm / W, 1 - y_mm / H, s, fontsize=PT_LETTER, fontweight="bold", ha="left", va="top")


def tint(color, frac):
    """frac of the colour mixed with white (0.4 = 40% tint)."""
    r, g, b = to_rgb(color)
    return (1 - frac + frac * r, 1 - frac + frac * g, 1 - frac + frac * b)


def text_on(rgba):
    """Black or white, whichever has the higher WCAG contrast on the cell colour."""
    lin = [x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in to_rgb(rgba)]
    L = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return "white" if 1.05 / (L + 0.05) > (L + 0.05) / 0.05 else INK


def box(ax, x0, y0, w, h, label=None, where="right", transform=None, label_gap_mm=1.0):
    """Highlight box (one style everywhere): 1.2 pt black rounded box with a 0.5 pt white inner line; optional 8 pt label 1 mm outside."""
    tr = transform or ax.transData
    outer = FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.12", fill=False, ec=HL, lw=1.2, transform=tr,
                           clip_on=False, zorder=10)
    inner = FancyBboxPatch((x0, y0), w, h, boxstyle="round,pad=0,rounding_size=0.12", fill=False, ec="white", lw=0.5, transform=tr,
                           clip_on=False, zorder=11)
    ax.add_patch(outer); ax.add_patch(inner)
    if label:
        from matplotlib.transforms import offset_copy
        d = label_gap_mm * MM * 72
        if where == "right":
            ax.text(x0 + w, y0 + h / 2, label, ha="left", va="center", fontsize=PT_LABEL, transform=offset_copy(tr, fig=ax.figure, x=d, y=0, units="points"), clip_on=False)
        elif where == "left":
            ax.text(x0, y0 + h / 2, label, ha="right", va="center", fontsize=PT_LABEL, transform=offset_copy(tr, fig=ax.figure, x=-d, y=0, units="points"), clip_on=False)
        elif where == "above":
            ax.text(x0 + w / 2, y0 + h, label, ha="center", va="bottom", fontsize=PT_LABEL, transform=offset_copy(tr, fig=ax.figure, x=0, y=d, units="points"), clip_on=False)
        elif where == "below":
            ax.text(x0 + w / 2, y0, label, ha="center", va="top", fontsize=PT_LABEL, transform=offset_copy(tr, fig=ax.figure, x=0, y=-d, units="points"), clip_on=False)
    return outer


def family_bar(ax, ys, methods, x=-0.62, width=0.16, transform=None):
    for y, m in zip(ys, methods):
        ax.add_patch(Rectangle((x, y - 0.5), width, 1.0, color=FAMILY[m], lw=0, clip_on=False, transform=transform or ax.transData))


def family_key(fig, x_mm, y_mm, ncol=3, size_pt=PT_LABEL):
    """Three-entry family key (2.5 mm squares) with its top-left corner at (x_mm, y_mm) from the figure's top-left corner."""
    W, H = fig.get_size_inches() / MM
    hs = [Rectangle((0, 0), 1, 1, color=c, lw=0) for c in (DEEP, STAT, FREE)]
    return fig.legend(hs, [FNAME[c] for c in (DEEP, STAT, FREE)], loc="upper left", bbox_to_anchor=(x_mm / W, 1 - y_mm / H), ncol=ncol,
                      fontsize=size_pt, handlelength=2.5 * MM * 72 / size_pt, handleheight=2.5 * MM * 72 / size_pt, handletextpad=2.0 * MM * 72 / size_pt,
                      columnspacing=1.5, borderaxespad=0, frameon=False)


def save(fig, path_noext, max_width_mm=WIDTH_MM, exact_width=False):
    """Save PDF and PNG with a 1 mm white margin; report the built size and warn if wider than max_width_mm.

    exact_width: pad the tight box left and right so that the page is max_width_mm wide (the drawing keeps its size)."""
    from matplotlib.transforms import Bbox
    box_ = "tight"
    if exact_width:
        fig.canvas.draw()
        b = fig.get_tightbbox(fig.canvas.get_renderer())
        x0, x1, w = b.x0 - MM, b.x1 + MM, max_width_mm * MM
        if x1 - x0 > w + 0.3 * MM:
            raise RuntimeError(f"{path_noext}: content {(x1 - x0) / MM:.1f} mm is wider than {max_width_mm} mm")
        x0 = max(min(x0, 0.0), x1 - w)                       # the canvas itself (0 to w) when the content fits it
        box_ = Bbox([[x0, b.y0 - MM], [x0 + w, b.y1 + MM]])
    for ext in ("pdf", "png"):
        kw = dict(bbox_inches="tight", pad_inches=1 * MM) if box_ == "tight" else dict(bbox_inches=box_)
        fig.savefig(f"{path_noext}.{ext}", dpi=600 if ext == "pdf" else 300, **kw)
    import subprocess
    try:
        out = subprocess.run(["pdfinfo", f"{path_noext}.pdf"], capture_output=True, text=True).stdout
        w, h = [float(x) for x in out.split("Page size:")[1].split("pts")[0].split("x")]
        wmm, hmm = w / 72 * 25.4, h / 72 * 25.4
        print(f"{os.path.basename(path_noext)}: {wmm:.1f} x {hmm:.1f} mm" + ("  WARNING: wider than %.1f mm" % max_width_mm if wmm > max_width_mm + 0.3 else ""))
    except Exception:  # noqa: BLE001
        pass
