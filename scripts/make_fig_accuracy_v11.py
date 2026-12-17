"""Manuscript V11: copy of scripts/make_fig_accuracy_v10.py (Figure 5, accuracy) with the label and layout fixes of the one-week plan;
data, numbers and asserts unchanged; same 172 x 150 mm canvas. Writes docs/figures/nar_fig_accuracy_v11.pdf/.png.
- V10-G1: A column headers turned 90 degrees, 8 pt, dataset and "n = 12" on two lines (as Figures 2 and 4); A colour bar 23 mm (it
  would otherwise reach the DLPFC header) with labels at 0, 0.5 and 1.
- V10-G3: the double box marks the reference only (linear diffusion row names, "Reference" in B, the linear-diffusion row in C); the
  highest value per column in A is bold and underlined (0.5 pt line in the text colour) instead of boxed.
- V9-G9: reference label boxes 1.0 mm (ink) from the text left and right; vertically as much as the 3.2-3.4 mm rows allow.
- F5-3 / V9-G6: B key "Interval above zero", "Unresolved"; F5-4: no white cell lines through the n.a. row of C.
- V10-F5-3: D title "Added methods". F5-5: E key moved out of the plot to a row under the E title ("Section (own clustering)",
  "Median (matched clustering)"); E rows 3.2 mm (V10 3.4) so the panel keeps its height.
- V10-F5-1 / F5-7 / F5-8: F marks are a 2.0 mm ring (untuned, 0.6 pt line) with a 1.2 mm filled dot (tuned) drawn on top; NichePCA
  labelled "Same test ARI" 2 mm right of its mark, BANKSY "Setting unchanged" 2 mm left of its mark; key "Untuned", "Tuned".
- V10-F5-2: F row "BANKSY λ = 0.8" (the equal-tuning arm ran BANKSY at lambda 0.8: scripts/r5_tuning.py, ARM_A). F title
  "Equal-tuning arm" (no comma; V10 "Equal tuning, training-free methods").
- V10-G2: letters as in V10 (x = 1.0 mm in the first column, same top in the first row).

V10 notes: Figure 5 of manuscript V10 (accuracy; the file keeps the old fig4 name). The V9 figure (scripts/make_fig_accuracy_v9.py) rebuilt with
figstyle_v10 at 172 mm wide and at most 150 mm tall (8 pt at final size, placed with no scaling). Data, numbers, colours and highlight
boxes are the V9 ones; only the layout changes:
- rows 3.4 mm (A-C, E) and 3.3 mm (D, F) instead of 4.4 mm; A-C keep one shared row order side by side;
- A keeps 9 mm cells (NG-8); its colour bar moves to the free corner above the row names, under the panel title "Mean ARI" (so its
  own "Mean ARI" label is dropped), and the family key (two columns) moves under A;
- B and C are narrower (35 and 35.5 mm); D and F are stacked on the left of the bottom row, E on the right; E's axis label is
  right-aligned with its axis (it is wider than the axis);
- F's untuned / tuned key moves from inside the plot (where it sat against NichePCA's point) to F's title row;
- highlight boxes around row names are 3.1 mm tall (fixed in mm, not a fraction of the row) so they clear the 8 pt text;
- B/D key wording: "interval above zero" / "unresolved" (no interval lies below zero; asserted).
Built size: 171.0 x 149.3 mm.
Panels:
(A) mean ARI with matched clustering on the shared accuracy scale (YlGnBu 0-1), 9 mm cells, two decimals per dataset and three in the
    Brain / Other summary columns (F4-N2), highlight box on the highest value per column and on every value tied with it at the shown
    precision; linear diffusion's row name boxed (F4-N1);
(B) half-eye densities of the 5000 hierarchical-bootstrap draws of linear diffusion minus each method; 95% interval bar in the dark
    family shade when above zero and in a 40% family tint when unresolved (F4-N4; BayesSpace drawn as unresolved); "Reference" in the
    linear-diffusion row with no line through it (F4-N1); half a row of space below the last (BayesSpace) density (F4-N3);
(C) rank probability (Purples, 0-0.6, labelled colour bar);
(D) linear diffusion minus each of the five added methods under MATCHED clustering (results/v9_added_matched.npz/.json,
    scripts/v9_added_matched.py);
(E) held-out whole-brain MERFISH (Allen ABC atlas, 3 sections): per-section ARI (own clustering, mean over seeds), box-and-strip sorted
    by median, with the median under matched clustering as an open diamond;
(F) equal-tuning arm (Table 1; results/v3_small_tables.json "table1"): test ARI untuned -> tuned for the five training-free methods.
Inputs: results/stats_cluster_aware.json, results/v8_boot_draws.npz, results/v9_added_matched.json/.npz, results/v3_small_tables.json.
Writes docs/figures/nar_fig4_accuracy_v10.pdf/.png.
python scripts/make_fig_accuracy_v10.py"""
import json, os, sys
from decimal import Decimal, ROUND_HALF_UP
import numpy as np
from scipy.stats import gaussian_kde
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v11 as S
plt = S.plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)

# ---------------------------------------------------------------- data (unchanged from V9)
cs = json.load(open(R("stats_cluster_aware.json"))); comp = {k.split("/", 1)[1]: v for k, v in cs["comparisons"].items() if k.startswith("robust/")}
mean_m = cs["means_robust"]
Z = np.load(R("v8_boot_draws.npz")); rank_names = list(Z["rank_names"]); ranks = Z["ranks"]
AM = json.load(open(R("v9_added_matched.json"))); AZ = np.load(R("v9_added_matched.npz"))
T1 = json.load(open(R("v3_small_tables.json")))["table1"]
DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}
NS = {"dlpfc": 12, "starmap": 3, "merfish": 5, "brca": 1, "stereo": 3}
RANKKEY = {"histar": "HiSTaR", "graphst": "GraphST", "banksy_l0.8": "BANKSY λ=0.8", "banksy_l0.2": "BANKSY λ=0.2", "spagcn": "SpaGCN",
           "stagate": "STAGATE", "sedr": "SEDR", "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN",
           "deepst": "DeepST", "bass": "BASS", "anisost": "AnisoST", "pca_gmm": "PCA", "linear_diffusion": "Linear diffusion"}
ms = [m for m in S.LAB if m in mean_m and len(mean_m[m]) == len(DS)]
ms.sort(key=lambda m: -np.mean([mean_m[m][d] for d in DS])); ms.append("bayesspace")
n = len(ms); LD = ms.index("linear_diffusion")
assert n == 17, ms
# V10 key has two verdicts only ("interval above zero", "unresolved"): check that no 95% interval in B or D lies below zero
assert all(comp[m]["ci95"][1] >= 0 for m in ms if m != "linear_diffusion"), "B: an interval lies below zero; add that verdict to the key"
assert all(v["matched"]["ci95"][1] >= 0 for v in AM["methods"].values()), "D: an interval lies below zero; add that verdict to the key"


def r4(v):
    return Decimal(f"{v:.4f}")


def fmt(v, nd, sign=False):
    """Half up from four decimals; Unicode minus."""
    q = r4(v).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP)
    s = f"{q:+.{nd}f}" if sign else f"{q:.{nd}f}"
    return s.replace("-", "−")


def text_on_cell(rgba):
    """Local stand-in for S.text_on: black or white, whichever has the higher WCAG contrast on the cell (S.text_on keeps black text
    on the 0.63-0.70 YlGnBu cells, contrast 3.6-4.1)."""
    lin = [u / 12.92 if u <= 0.04045 else ((u + 0.055) / 1.055) ** 2.4 for u in rgba[:3]]
    lum = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return "white" if 1.05 / (lum + 0.05) > (lum + 0.05) / 0.05 else S.INK


# ---------------------------------------------------------------- layout helpers (mm from the top-left corner)
H_MM = 150.0
fig = S.figure(H_MM)
W_MM = S.WIDTH_MM


def axmm(x, y, w, h):
    return fig.add_axes([x / W_MM, 1 - (y + h) / H_MM, w / W_MM, h / H_MM])


def ftext(x, y, s, **kw):
    kw.setdefault("ha", "left"); kw.setdefault("va", "top")
    return fig.text(x / W_MM, 1 - y / H_MM, s, **kw)


def title(x, y, s):
    ftext(x, y + 0.25, s, fontsize=S.PT_TITLE, fontweight="bold")


def panel(x, y, letter, s):
    """Panel letter at (x, y) and its title 4.5 mm to the right (the V9 spacing)."""
    S.letter(fig, x, y, letter); title(x + 4.5, y, s)


# Highlight boxes are drawn with S.box at figure level in a millimetre-based transform, so every box has the same 0.5 mm corner
# radius whatever the axis units (S.box rounds corners by 0.12 transform units; one unit here = 0.5 / 0.12 mm).
from matplotlib.transforms import Affine2D
U = 0.5 / 0.12
TRU = Affine2D().scale(U / W_MM, U / H_MM) + fig.transFigure     # transFigure follows the bbox-tight crop at save time


class _FigShim:                 # S.box only needs .add_patch (and .figure for labels); route the patches to the figure
    figure = fig
    @staticmethod
    def add_patch(p):
        fig.add_artist(p)


BOXES = []                      # deferred until the layout is final
LBH = 1.70                      # V11: half height (mm) of the boxes around text labels (V10 1.55); 3.4 mm rows allow no more
UNDER = []                      # V11 (V10-G3): column-best values, underlined after the layout is final


def _mm(px):
    return px / fig.dpi * 25.4


def box_data(ax, x0, y0, w, h):
    BOXES.append(("data", ax, x0, y0, w, h))


HALF_LINE = 0.6 * 25.4 / 72     # V11: half of the 1.2 pt box line (mm); the box path sits this far outside the visible inner edge


def box_label(ax, label_artist, i, padx_mm=1.0 + HALF_LINE, lbh=None):
    BOXES.append(("label", ax, label_artist, i, padx_mm, lbh))


def box_text(ax, text_artist, i, padx_mm=1.0 + HALF_LINE, lbh=None):
    BOXES.append(("label", ax, text_artist, i, padx_mm, lbh))


def draw_boxes():
    fig.set_dpi(600)            # V11: text extents at 600 dpi (at 100 dpi the hinted widths were 0.4 mm off the PDF ones)
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    for b in BOXES:
        if b[0] == "data":
            _, ax, x0, y0, w, h = b
            P = ax.transData.transform([[x0, y0], [x0 + w, y0 + h]])
            xa, xb = sorted(_mm(P[:, 0])); ya, yb = sorted(_mm(P[:, 1]))
        else:
            _, ax, art, i, pad, lbh = b
            bb = art.get_window_extent(renderer=rend)
            xa, xb = _mm(bb.x0) - pad, _mm(bb.x1) + pad
            yc = _mm(ax.transData.transform([[0, i]])[0, 1])
            ya, yb = yc - (lbh or LBH), yc + (lbh or LBH)
        S.box(_FigShim, xa / U, ya / U, (xb - xa) / U, (yb - ya) / U, transform=TRU)


ROW = 3.4                       # mm per method row in A-C and E (V9: 4.4)
ROWB = 3.3                      # mm per row in D and F
TOP = 16.5                      # top of the A-C grids
NROWS = n + 0.5                 # half a row of space under the last row (F4-N3)
GH = NROWS * ROW
CW = 9.0                        # heat-map cell width (NG-8: at least 9 mm)
AX0 = 26.0                      # left edge of the A cells (row names start at 1 mm)
XA = [0, 1, 2, 3, 4, 5 + 1.5 / CW, 6 + 1.5 / CW]           # 1.5 mm gap before the summary columns
A_W = (XA[-1] + 1) * CW
LABPAD = 3.9 / 25.4 * 72        # row-name pad (pt) leaving room for the family bar

# ---------------------------------------------------------------- A: mean ARI
axA = axmm(AX0, TOP, A_W, GH)
cols = DS + ["brain", "other"]
VAL = np.full((n, len(cols)), np.nan)
for i, m in enumerate(ms):
    for j, d in enumerate(DS):
        VAL[i, j] = mean_m[m].get(d, np.nan)
    br = [mean_m[m].get(d) for d in DS[:3]]; ot = [mean_m[m].get(d) for d in DS[3:]]
    VAL[i, 5] = np.mean(br) if all(v is not None for v in br) else np.nan
    VAL[i, 6] = np.mean(ot) if all(v is not None for v in ot) else np.nan
ND = [2, 2, 2, 2, 2, 3, 3]
STR = [[None if np.isnan(VAL[i, j]) else fmt(VAL[i, j], ND[j]) for j in range(len(cols))] for i in range(n)]
best = np.nanargmax(VAL, axis=0)
boxed = {j: [i for i in range(n) if STR[i][j] is not None and STR[i][j] == STR[best[j]][j]] for j in range(len(cols))}
for i, m in enumerate(ms):
    for j, x in enumerate(XA):
        v = VAL[i, j]
        if np.isnan(v):
            axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=S.NA, lw=0)); axA.text(x, i, "n.a.", ha="center", va="center", fontsize=S.PT_LABEL, color=S.INK2)
        else:
            rgba = S.ACC(v); axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=rgba, lw=0))
            isbest = i in boxed[j]
            t_ = axA.text(x, i, STR[i][j], ha="center", va="center", fontsize=S.PT_LABEL, color=text_on_cell(rgba),
                          fontweight="bold" if (j >= 5 or isbest) else "normal")
            if isbest:
                UNDER.append(t_)
        axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, fill=False, ec="white", lw=0.6))
axA.set_xlim(-0.5, XA[-1] + 0.5); axA.set_ylim(NROWS - 0.5, -0.5)
# V11 (V10-G1): headers at 90 degrees, dataset and n on two lines, 1.2 mm above the cells (as Figures 2 and 4)
axA.set_xticks([])
for x, h_ in zip(XA, [f"{DSN[d]}\nn = {NS[d]}" for d in DS] + ["Brain", "Other"]):
    axA.annotate(h_, xy=(x, -0.5), xycoords="data", xytext=(0, 1.2 * 72 / 25.4), textcoords="offset points", ha="center", va="bottom",
                 rotation=90, multialignment="left", linespacing=1.15, fontsize=S.PT_LABEL, annotation_clip=False)
axA.set_yticks(range(n), [S.LAB[m] for m in ms]); axA.tick_params(axis="y", length=0, pad=4.1 / 25.4 * 72)
for sp in axA.spines.values(): sp.set_visible(False)
S.family_bar(axA, range(n), ms, x=-0.5 - 2.4 / CW, width=1.4 / CW)
panel(1.0, 1.0, "A", "Mean ARI")
# colour bar for A: in the free corner above the row names, under the panel title (which names the scale)
caxA = axmm(2.0, 8.4, 23.0, 1.8)      # V11: 23 mm (V10 25), so its "1" stays clear of the turned DLPFC header
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=S.ACC, norm=plt.Normalize(0, 1)), cax=caxA, orientation="horizontal", ticks=[0, 0.25, 0.5, 0.75, 1])
cb.ax.set_xticklabels(["0", "", "0.5", "", "1"]); cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=S.PT_LABEL, length=1.5, pad=1)

# ---------------------------------------------------------------- B / D: half-eye densities
XLIM = (-0.12, 0.48); XS = np.linspace(-0.3, 0.7, 800)
XT = [-0.1, 0, 0.1, 0.2, 0.3, 0.4]; XTL = ["−0.1", "0", "0.1", "0.2", "0.3", "0.4"]


def guides(ax, skip_rows=(), nrow=None):
    """Equivalence band and zero line, drawn in row segments that skip the reference row (no line through 'Reference')."""
    edges = [-0.5]
    for r in sorted(skip_rows):
        edges += [r - 0.5, r + 0.5]
    edges.append(nrow - 0.5 + 0.5)
    for a_, b_ in zip(edges[::2], edges[1::2]):
        if b_ > a_:
            ax.add_patch(Rectangle((-0.03, a_), 0.06, b_ - a_, color=S.NA, lw=0, zorder=0))
            ax.plot([0, 0], [a_, b_], color=S.INK, lw=0.5, zorder=1, solid_capstyle="butt")


def halfeye(ax, i, d, lo, hi, col, resolved):
    y = gaussian_kde(d)(XS); y = y / y.max() * 0.74
    base = i + 0.36
    ax.fill_between(XS, base - y, base, color=S.tint(col, 0.22), lw=0, zorder=2)
    ax.plot(XS, base - y, color=S.tint(col, 0.55), lw=0.4, zorder=2)
    bc = col if resolved else S.tint(col, 0.4)
    ax.plot([lo, hi], [base, base], color="white", lw=3.2, solid_capstyle="butt", zorder=3)
    ax.plot([lo, hi], [base, base], color=bc, lw=2.0, solid_capstyle="butt", zorder=4)
    ax.plot(np.median(d), base, "o", ms=3.4, mfc="white", mec=bc, mew=1.0, zorder=5)


def style_diff(ax, nrow):
    ax.set_ylim(nrow - 0.5 + 0.5, -0.5); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlim(*XLIM); ax.set_xticks(XT, XTL)
    ax.tick_params(axis="x", pad=1.5)
    for x in XT:
        ax.axvline(x, color=S.GRID, lw=0.25, zorder=0)


BX0, BW = 93.5, 35.0
axB = axmm(BX0, TOP, BW, GH)
guides(axB, skip_rows=[LD], nrow=n)
for i, m in enumerate(ms):
    if m == "linear_diffusion":
        t = axB.text(0.18, i, "Reference", ha="center", va="center_baseline", fontsize=S.PT_LABEL)   # V11: ink centred in its box
        continue
    c = comp[m]; lo, hi = c["ci95"]
    halfeye(axB, i, Z["d__robust__" + m], lo, hi, S.FAMILY[m], resolved=(lo > 0 and m != "bayesspace"))
style_diff(axB, n)
axB.set_xlabel("Linear diffusion − method (ARI)", labelpad=1.5)
box_text(axB, t, LD)
panel(BX0 - 0.5, 1.0, "B", "Difference")
# key for B and D (F4-N4): dark family shade = interval above zero, 40% tint = unresolved
fam = (S.DEEP, S.STAT, S.FREE)
h_dark = tuple(Line2D([], [], color=c, lw=2.0, solid_capstyle="butt") for c in fam)
h_light = tuple(Line2D([], [], color=S.tint(c, 0.4), lw=2.0, solid_capstyle="butt") for c in fam)
h_band = Patch(color=S.NA, lw=0)
fig.legend([h_dark, h_light, h_band], ["Interval above zero", "Unresolved", "±0.03 ARI margin"],
           handler_map={tuple: HandlerTuple(ndivide=None, pad=0.15)}, loc="upper left",
           bbox_to_anchor=((BX0 + 0.5) / W_MM, 1 - 5.3 / H_MM), ncol=1, fontsize=S.PT_LABEL, handlelength=2.6, handletextpad=0.5,
           labelspacing=0.2, borderaxespad=0, borderpad=0, frameon=False)

# ---------------------------------------------------------------- C: rank probability
CX0, CWW = 132.5, 35.5
axC = axmm(CX0, TOP, CWW, GH)
NR = ranks.shape[1]
NA_ROWS = [i for i, m in enumerate(ms) if RANKKEY.get(m) not in rank_names]
for i, m in enumerate(ms):
    key = RANKKEY.get(m)
    if key not in rank_names:
        axC.add_patch(Rectangle((0.5, i - 0.5), NR, 1, color=S.NA, lw=0))
        axC.text(NR / 2 + 0.5, i, "n.a. (Visium only)", ha="center", va="center", fontsize=S.PT_LABEL, color=S.INK2)
        continue
    j = rank_names.index(key); p = np.bincount(ranks[:, j], minlength=NR + 1)[1:] / ranks.shape[0]
    for r_, pv in enumerate(p, start=1):
        axC.add_patch(Rectangle((r_ - 0.5, i - 0.5), 1, 1, color=S.PROB(min(pv, 0.6) / 0.6), lw=0))
for i in range(n):              # V11 (F5-4): the cell lines skip the n.a. row
    if i in NA_ROWS:
        continue
    for r_ in range(1, NR + 2):
        axC.plot([r_ - 0.5] * 2, [i - 0.5, i + 0.5], color="white", lw=0.3, solid_capstyle="butt")
for i in range(n + 1):
    axC.plot([0.5, NR + 0.5], [i - 0.5] * 2, color="white", lw=0.3)
box_data(axC, 0.5 + 0.06, LD - 0.44, NR - 0.12, 0.88)
axC.set_xlim(0.5, NR + 0.5); axC.set_ylim(NROWS - 0.5, -0.5); axC.set_yticks([])
axC.set_xticks([1, 4, 8, 12, 16]); axC.set_xlabel("Rank (1 = best)", labelpad=1.5); axC.tick_params(axis="x", pad=1.5)
axC.spines["left"].set_visible(False)
panel(CX0 - 4.0, 1.0, "C", "Rank probability")
caxC = axmm(CX0 + 1.5, 9.6, CWW - 5.0, 1.8)
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.PROB, norm=plt.Normalize(0, 0.6)), cax=caxC, orientation="horizontal", ticks=[0, 0.2, 0.4, 0.6])
cb2.ax.set_xticklabels(["0", "0.2", "0.4", "≥0.6"]); cb2.outline.set_linewidth(0.3); cb2.ax.tick_params(labelsize=S.PT_LABEL, length=1.5, pad=1)
ftext(CX0 + 1.5 + (CWW - 5.0) / 2, 5.3, "Share of resamples", ha="center")

# family key under A (two columns)
YB = TOP + GH                   # bottom of the A-C grids
S.family_key(fig, 1.0, YB - 0.4, ncol=2)       # starts 1.3 mm under the BayesSpace cells (the grid keeps half a row free)

# ---------------------------------------------------------------- D: added methods, matched clustering
Y2 = YB + 9.0                   # top of the bottom block (titles of D and E)
ADDED = sorted(["cellcharter", "mender", "spatialpca", "precast", "drsc"], key=lambda m: AM["methods"][m]["matched"]["delta"])
DX0, DW = 19.5, 33.0
DROWS = len(ADDED)
DY = Y2 + 7.6                   # D grid top: title row, then the column header of the numbers
axD = axmm(DX0, DY, DW, (DROWS + 0.5) * ROWB)
guides(axD, nrow=DROWS)
for i, m in enumerate(ADDED):
    x = AM["methods"][m]["matched"]; lo, hi = x["ci95"]
    halfeye(axD, i, AZ["d__matched__" + m], lo, hi, S.FAMILY[m], resolved=lo > 0)
    ftext(DX0 + DW + 2.0, DY + (i + 0.5) * ROWB, f"{fmt(x['delta'], 3, True)} ({fmt(lo, 3, True)}, {fmt(hi, 3, True)})", va="center")
style_diff(axD, DROWS)
axD.set_yticks(range(DROWS), [S.LAB[m] for m in ADDED]); axD.tick_params(axis="y", length=0, pad=LABPAD)
for tl in axD.get_yticklabels(): tl.set_fontsize(S.PT_LABEL)
S.family_bar(axD, range(DROWS), ADDED, x=XLIM[0] - (2.2 / DW) * (XLIM[1] - XLIM[0]), width=(1.4 / DW) * (XLIM[1] - XLIM[0]))
axD.set_xlabel("Linear diffusion − method (ARI)", labelpad=1.5)
ftext(DX0 + DW + 2.0, DY - 0.5, "Difference (95% interval)", va="bottom")
panel(1.0, Y2, "D", "Added methods")     # V11 (V10-F5-3)

# ---------------------------------------------------------------- F: equal tuning
FY = DY + (DROWS + 0.5) * ROWB + 8.8
FM = sorted(["linear_diffusion", "anisost", "banksy", "nichepca", "pca_gmm"], key=lambda m: -T1[m]["tuned"])
FKEY = {"banksy": "banksy_l0.8"}
FX0, FW = 26.0, 60.0            # V11: 26.0 as A (V10 25.5): the row name "BANKSY λ = 0.8" starts at 1 mm, as in A
axF = axmm(FX0, FY + 5.0, FW, len(FM) * ROWB)
PT = 72 / 25.4                  # points per mm
RING_MM, RING_LW, DOT_MM = 2.0, 0.6, 1.2       # V11 (V10-F5-1): ring 2.0 mm outer diameter (0.6 pt line), filled dot 1.2 mm on top
RING_MS = RING_MM * PT - RING_LW               # marker path diameter (pt)
FXL = (0.33, 0.56)
MM2X = (FXL[1] - FXL[0]) / FW                  # data units per mm on the F axis
for i, m in enumerate(FM):
    col = S.FAMILY[FKEY.get(m, m)]; u, t_ = T1[m]["untuned"], T1[m]["tuned"]
    axF.plot([u, t_], [i, i], color=S.tint(col, 0.4), lw=1.6, solid_capstyle="butt", zorder=2)
    axF.plot(u, i, "o", ms=RING_MS, mfc="white", mec=col, mew=RING_LW, zorder=3)
    axF.plot(t_, i, "o", ms=DOT_MM * PT, mfc=col, mew=0, zorder=4)
    if m == "banksy":           # text 2 mm left of the ring's outer edge
        axF.text(min(u, t_) - (RING_MM / 2 + 2.0) * MM2X, i, "Setting unchanged", ha="right", va="center_baseline", fontsize=S.PT_LABEL)
    if m == "nichepca":         # V11 (F5-7): tuned and untuned test ARI both 0.451; text 2 mm right of the ring's outer edge
        assert f"{u:.3f}" == f"{t_:.3f}", (u, t_)
        axF.text(max(u, t_) + (RING_MM / 2 + 2.0) * MM2X, i, "Same test ARI", ha="left", va="center_baseline", fontsize=S.PT_LABEL)
axF.set_ylim(len(FM) - 0.5, -0.5); axF.set_xlim(*FXL)
axF.set_xticks([0.35, 0.4, 0.45, 0.5, 0.55], ["0.35", "0.40", "0.45", "0.50", "0.55"]); axF.tick_params(axis="x", pad=1.5)
for x in [0.35, 0.4, 0.45, 0.5, 0.55]:
    axF.axvline(x, color=S.GRID, lw=0.25, zorder=0)
axF.set_yticks(range(len(FM)), [S.LAB[FKEY.get(m, m)] for m in FM])     # V11 (V10-F5-2): "BANKSY λ = 0.8" as in A-E
axF.tick_params(axis="y", length=0, pad=LABPAD); axF.spines["left"].set_visible(False)
S.family_bar(axF, range(len(FM)), [FKEY.get(m, m) for m in FM], x=0.33 - (2.2 / FW) * 0.23, width=(1.4 / FW) * 0.23)
axF.set_xlabel(f"Test ARI ({T1['linear_diffusion']['n_sections']} test sections, seeds 0–2)", labelpad=1.5)
# V10: the untuned / tuned key moves out of the plot (at 3.3 mm rows it sat against NichePCA's point) into the title row, one row,
# ending 2.5 mm right of the axis (clear of the title; the E row names at this height start at x > 96 mm)
fig.legend([Line2D([], [], ls="none", marker="o", ms=RING_MS, mfc="white", mec=S.FREE, mew=RING_LW),
            Line2D([], [], ls="none", marker="o", ms=DOT_MM * PT, mfc=S.FREE, mew=0)], ["Untuned", "Tuned"],
           loc="upper right", bbox_to_anchor=((FX0 + FW + 2.5) / W_MM, 1 - (FY + 0.55) / H_MM), ncol=2, fontsize=S.PT_LABEL, handletextpad=0.2,
           columnspacing=1.0, borderaxespad=0, borderpad=0, handlelength=1.0, frameon=False)
box_label(axF, axF.get_yticklabels()[FM.index("linear_diffusion")], FM.index("linear_diffusion"), lbh=1.65)
panel(1.0, FY, "F", "Equal-tuning arm")     # V11: no comma (V10 "Equal tuning, training-free methods"); the term of Table 1

# ---------------------------------------------------------------- E: whole-brain MERFISH
WB = AM["wholebrain"]["methods"]
EM = [m for m, v in WB.items() if v["own"]["n_sections"] == 3]
EM.sort(key=lambda m: -WB[m]["own"]["median"])
EX0, EW = 113.0, 55.0
EY = Y2 + 8.2                   # V11: the key takes a row under the title (V10: plot at Y2 + 5.0) ...
ROWE = (Y2 + 5.0 + len(EM) * ROW - EY) / len(EM)    # ... and the rows shrink so the panel ends where it did (3.2 mm, V10 3.4)
axE = axmm(EX0, EY, EW, len(EM) * ROWE)
for i, m in enumerate(EM):
    col = S.FAMILY[m]; v = np.array([x["mean"] for x in WB[m]["own"]["sections"].values()])
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    axE.plot([v.min(), q1], [i, i], color=col, lw=0.6, zorder=2); axE.plot([q3, v.max()], [i, i], color=col, lw=0.6, zorder=2)
    axE.add_patch(Rectangle((q1, i - 0.3), q3 - q1, 0.6, fc=S.tint(col, 0.4), ec=col, lw=0.6, zorder=2))
    axE.plot([med, med], [i - 0.3, i + 0.3], color=col, lw=1.4, solid_capstyle="butt", zorder=3)
    axE.plot(v, [i] * 3, "o", ms=3.0, mfc=col, mec="white", mew=0.4, zorder=4)
    if "matched" in WB[m]:
        axE.plot(WB[m]["matched"]["median"], i, "D", ms=3.4, mfc="white", mec=col, mew=0.9, zorder=5)
axE.set_ylim(len(EM) - 0.5, -0.5); axE.set_xlim(0, 0.7)
axE.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7], ["0", "0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7"]); axE.tick_params(axis="x", pad=1.5)
for x in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]:
    axE.axvline(x, color=S.GRID, lw=0.25, zorder=0)
axE.set_yticks(range(len(EM)), [S.LAB[m] for m in EM]); axE.tick_params(axis="y", length=0, pad=LABPAD)
axE.spines["left"].set_visible(False)
S.family_bar(axE, range(len(EM)), EM, x=-(2.2 / EW) * 0.7, width=(1.4 / EW) * 0.7)
axE.set_xlabel("ARI per section (own clustering, mean of 3 seeds)", labelpad=1.5, loc="right")   # V10: right-aligned (wider than the axis)
fig.legend([Line2D([], [], ls="none", marker="o", ms=3.0, mfc=S.FREE, mec="white", mew=0.4),
            Line2D([], [], ls="none", marker="D", ms=3.4, mfc="white", mec=S.FREE, mew=0.9)],
           ["Section (own clustering)", "Median (matched clustering)"], loc="upper right",
           bbox_to_anchor=((EX0 + EW) / W_MM, 1 - (Y2 + 4.6) / H_MM), ncol=2, fontsize=S.PT_LABEL, handletextpad=0.3,
           columnspacing=1.2, borderaxespad=0, borderpad=0, handlelength=1.0, frameon=False)     # V11 (F5-5): outside the plot
box_label(axE, axE.get_yticklabels()[EM.index("linear_diffusion")], EM.index("linear_diffusion"), lbh=1.6)
panel(EX0 - 25.0, Y2, "E", "Held-out whole-brain MERFISH")

box_label(axA, axA.get_yticklabels()[LD], LD)
draw_boxes()


def draw_underlines():
    """V11 (V10-G3): 0.5 pt underline, in the text colour, 0.35 mm under the baseline of each column-best value in A."""
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    for t_ in UNDER:
        bb = t_.get_window_extent(renderer=rend)
        _, _, d = rend.get_text_width_height_descent("lp", t_.get_fontproperties(), ismath=False)
        yb = _mm(bb.y0 + d) - 0.35 - 0.5 * 25.4 / 72 / 2
        x0, x1 = _mm(bb.x0) + 0.1, _mm(bb.x1) - 0.1
        fig.add_artist(Line2D([x0 / W_MM, x1 / W_MM], [yb / H_MM, yb / H_MM], transform=fig.transFigure, color=t_.get_color(), lw=0.5,
                              solid_capstyle="butt", zorder=12))


draw_underlines()
OUT = os.path.join(ROOT, "docs", "figures", "nar_fig_accuracy_v11")
S.save(fig, OUT)
print("rows:", ms)
print("boxed per column:", {cols[j]: [ms[i] for i in v] for j, v in boxed.items()})
print("D order:", ADDED, "| E order:", EM, "| F order:", FM)
