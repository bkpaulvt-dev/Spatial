"""Figure 2 of manuscript V10 (variance of the clustering step): the V9 figure (scripts/make_fig_robust_v9.py) rebuilt at 172 mm wide
and at most 150 mm tall with scripts/figstyle_v10.py (8 pt labels, 9 pt bold titles, 10 pt bold letters, Arial), placed at natural size.

Layout (content 170 x 146 mm; S.save adds 1 mm per side). The V9 two-line horizontal headers needed 14.5 mm per dataset column; V10 turns
the headers by 90 degrees (two lines: dataset, n), so the dataset columns are 9 mm wide (NG-8) and the figure has two rows instead of three:
  row 1: row labels | A | B | keys (colour bars of A/B and C; the STARmap note of B next to B's headers);
  row 2: row labels | C | E | D, family key under D.
A, B, C and E share one row order and one set of row labels (methods ordered by their mean range over all sections, as in V9);
E is therefore no longer sorted by its own value (same 14 numbers). D is the V9 box-and-strip turned horizontal (datasets in rows).
The box keys ("largest range", "linear diffusion", "cortex") are on the title line of their panel, as the V9 keys of A and B.
All numbers are those of V9: asserts results/v8_fig2_numbers.json and results/v9_fig2_numbers.json (writes no numbers file).
python scripts/make_fig_robust_v10.py"""
import json, os, sys
import numpy as np, pandas as pd
from itertools import combinations
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import make_figures_nar as F           # data helpers only (load_mclust_seed, ranges); it sets its own rcParams on import
import matplotlib
matplotlib.rcdefaults()
import figstyle_v10 as S
plt = S.plt
from matplotlib.patches import Rectangle
from matplotlib.transforms import Affine2D
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)

# ------------------------------------------------------------------ data (as V8)
DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}
NS = {"dlpfc": 12, "starmap": 3, "merfish": 5, "brca": 1, "stereo": 3}
L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
rows, sds, two = [], [], []
for r in L:
    a = np.array([f["ARI"] for f in r["fits"]]); ll = np.array([f["ll"] for f in r["fits"]])
    assert np.isclose(a[np.argmax(ll)], r["ARI_bestll"])
    rows.append(dict(dataset=r.get("dataset", "dlpfc"), method=r["method"], slice=str(r["slice"]), rng=a.max() - a.min(),
                     rho=spearmanr(ll, a).statistic, gain=r["ARI_bestll"] - a.mean()))
    sds.append(a.std(ddof=1)); two.append(np.mean([abs(x - y) for x, y in combinations(a, 2)]))
LT = pd.DataFrame(rows)
MS = F.load_mclust_seed(); SR = F.ranges(MS, "seed", 2)
order = LT.groupby("method").rng.mean().sort_values(ascending=False).index.tolist(); n = len(order)
COLS = DS + ["all"]


def table(df, col, agg, skip=()):
    M = np.full((n, len(COLS)), np.nan)
    for i, m in enumerate(order):
        g = df[df.method == m]
        for j, d in enumerate(DS):
            if d in skip: continue
            v = g[g.dataset == d][col].dropna()
            if len(v): M[i, j] = agg(v)
        v = g[~g.dataset.isin(skip)][col].dropna()
        if len(v): M[i, -1] = agg(v)
    return M


A = table(LT, "rng", np.mean); B = table(SR, "rng", np.mean, skip=("starmap",)); C = table(LT, "rho", np.median)
iH, iL = order.index("histar"), order.index("linear_diffusion")
v8 = json.load(open(R("v8_fig2_numbers.json")))
chk = dict(n_embeddings=len(L), sd_mean=float(np.mean(sds)), two_start_mean=float(np.mean(two)), hist_starmap_A=float(A[iH, 1]),
           ld_dlpfc_B=float(B[iL, 0]), ld_merfish_B=float(B[iL, 2]), merfish_C_neg=int(np.sum(C[:, 2] < 0)),
           merfish_C_n=int(np.sum(~np.isnan(C[:, 2]))))
for k, v in chk.items():
    assert np.isclose(v, v8[k], rtol=0, atol=1e-12), (k, v, v8[k])
assert np.all(np.isnan(B[:, 1])), "B: STARmap column expected all n.a."
assert np.nanargmax(A[:, :5]) == iH * 5 + 1, "largest range expected at HiSTaR, STARmap"

v9 = json.load(open(R("v9_fig2_numbers.json")))          # V10: the V9 numbers of the new panels D and E are unchanged
Eg = LT.groupby("method").gain.mean()
assert set(Eg.index) == set(order) and all(np.isclose(Eg[m], v9["E_gain_by_method"][m], rtol=0, atol=1e-12) for m in order)
assert all(np.isclose(LT[LT.dataset == c].rng.median(), v9["D_median_range"][c], rtol=0, atol=1e-12) for c in DS)
assert np.isclose(LT.rng.median(), v9["D_median_range_all"], rtol=0, atol=1e-12) and np.isclose(LT.rng.max(), v9["D_max_range"], rtol=0, atol=1e-12)
assert len(LT) == v9["D_n"] and int((LT.rng > 0.03).sum()) == v9["D_n_range_above_0p03"] and int((Eg > 0).sum()) == v9["E_n_methods_positive"]

# ------------------------------------------------------------------ canvas in mm (content 170 mm; S.save adds 1 mm per side)
RH = 3.55                                         # row pitch (mm); V9 3.9
CW, GAP, CWA = 9.0, 1.5, 9.0                      # dataset column (NG-8: 9 mm), gap before "All", "All" column
XLAB, XBAR = 21.2, 23.2                           # row labels end at XLAB; family bar XBAR..XBAR+1.5
XA = 25.7                                         # left edge of the A and C heat maps
XAE = XA + 5 * CW + GAP + CWA                     # right edge of A and C (81.2)
XB = XAE + 4.5                                    # left edge of B and of E's axes area
XLB = XB - 1.5                                    # letters of B and D
XBE = XB + 4 * CW + GAP + CWA                     # right edge of B (132.2)
HDR = 21.5                                        # title line + rotated headers above the cells (each row)
Y1 = HDR; Y2T = Y1 + 14 * RH + 3.5; Y2 = Y2T + HDR
W, H = 170.0, round(Y2 + 14 * RH + 0.1, 1)
fig = S.figure(H, W); fig.set_dpi(600)                   # text widths (tw) at print resolution
ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.set_axis_off()
for sp in ov.spines.values(): sp.set_visible(False)
TICK = dict(length=0, pad=6)                     # no tick marks; labels 2 mm from the axis line (NG-10)
KB = 0.5 / 0.12                                   # mm per S.box unit: the box's 0.12 rounding becomes 0.5 mm
TB = Affine2D().scale(KB) + ov.transData
REN = fig.canvas.get_renderer()


def rect(x, y, w, h, **kw):                       # (x, y) = top-left corner in mm from the top-left of the content
    ov.add_patch(Rectangle((x, H - y - h), w, h, **kw))


def text(x, y, s, **kw):
    kw.setdefault("fontsize", S.PT_LABEL)
    return ov.text(x, H - y, s, **kw)


def tw(s, size=S.PT_LABEL, weight="normal"):     # text width in mm
    t = ov.text(0, 0, s, fontsize=size, fontweight=weight); w = t.get_window_extent(REN).width / fig.dpi * 25.4; t.remove(); return w


def box(x, y, w, h, label=None, where="right"):
    return S.box(ov, x / KB, (H - y - h) / KB, w / KB, h / KB, label=label, where=where, transform=TB)


def axes_mm(x, y, w, h):
    ax = fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H]); ax.patch.set_alpha(0); return ax


def letter(x, y, s):                              # kept 0.3 mm inside the content edge (PDF glyph bounds differ slightly from Agg)
    text(max(x, 0.3), max(y, 0.3), s, fontsize=S.PT_LETTER, fontweight="bold", ha="left", va="top")


def title(x, y, s, **kw):                         # left-aligned, 4.5 mm right of the panel letter
    text(x, y, s, fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top", **kw)


def family_key(x_mm, y_mm, ncol=1):
    """S.family_key with a 2 mm gap between swatch and text (NG-10; the shared helper uses 0.5 em = 1.4 mm)."""
    hs = [Rectangle((0, 0), 1, 1, color=c, lw=0) for c in (S.DEEP, S.STAT, S.FREE)]
    em = S.PT_LABEL * 25.4 / 72
    return fig.legend(hs, [S.FNAME[c] for c in (S.DEEP, S.STAT, S.FREE)], loc="upper left", bbox_to_anchor=(x_mm / W, 1 - y_mm / H),
                      ncol=ncol, fontsize=S.PT_LABEL, handlelength=2.5 / em, handleheight=2.5 / em, handletextpad=2.0 / em,
                      columnspacing=4.0 / em, labelspacing=0.35, borderaxespad=0, borderpad=0, frameon=False)


def fmt2(v, zero_plain=True):
    s = f"{v:.2f}"
    if zero_plain and abs(v) < 0.005: s = "0.00"
    return s.replace("-", "−")


def colx(x0, ncol):
    xs = [x0 + j * CW for j in range(ncol)]; xs.append(x0 + ncol * CW + GAP); return xs, [CW] * ncol + [CWA]


def heat(x0, y0, M, cmap, vmin, vmax, cols, heads, fmt):
    xs, ws = colx(x0, len(cols) - 1)
    for i in range(n):
        for j, c in enumerate(cols):
            v = M[i, c]; yt = y0 + i * RH
            if np.isnan(v):
                fc, lab, col = S.NA, "n.a.", S.INK
            else:
                fc = cmap((v - vmin) / (vmax - vmin)); lab = fmt(v); col = S.text_on(fc)
            rect(xs[j], yt, ws[j], RH, fc=fc, ec="white", lw=0.6)
            text(xs[j] + ws[j] / 2, yt + RH / 2, lab, ha="center", va="center_baseline", color=col,
                 fontweight="bold" if j == len(cols) - 1 else "normal", gid="cellval")
    for j, h_ in enumerate(heads):                # V10: headers turned by 90 degrees (dataset, then n), 2 mm above the cells
        text(xs[j] + ws[j] / 2, y0 - 2.0, h_, ha="center", va="bottom", rotation=90, multialignment="left", linespacing=1.15,
             gid="header")
    return xs, ws


def rowlabels(y0, methods, xr=XLAB, xb=XBAR):
    for i, m in enumerate(methods):
        text(xr, y0 + i * RH + RH / 2, S.LAB[m], ha="right", va="center_baseline")
        rect(xb, y0 + i * RH, 1.5, RH, fc=S.FAMILY[m], lw=0)


def key_glyph_right(x_right, y_top, label):       # "[box] label" right-aligned at x_right (a key for a box on an interior cell)
    w = tw(label); xt = x_right - w; gw_ = 5.0
    box(xt - 2.0 - gw_, y_top + 0.35, gw_, 2.6)
    text(xt, y_top + 1.65, label, ha="left", va="center_baseline")


HEAD = {c: f"{DSN[c]}\nn = {NS[c]}" for c in DS}
# ------------------------------------------------------------------ row 1: A and B (one set of row labels), keys at the right
letter(0, 0, "A"); title(4.5, 0.25, "20 single-start fits")
rowlabels(Y1, order)
xsA, wsA = heat(XA, Y1, A, S.VAR, 0.0, 0.5, [0, 1, 2, 3, 4, 5], [HEAD[c] for c in DS] + ["All\nn = 24"], fmt2)
box(xsA[1] + 0.5, Y1 + iH * RH + 0.15, CW - 1.0, RH - 0.3)                     # HiSTaR on STARmap
key_glyph_right(XAE, 0.25, "largest range")
letter(XLB, 0, "B"); title(XLB + 4.5, 0.25, "R mclust, 10 seeds")
xsB, wsB = heat(XB, Y1, B, S.VAR, 0.0, 0.5, [0, 2, 3, 4, 5], [HEAD[c] for c in ["dlpfc", "merfish", "brca", "stereo"]] + ["All\nn = 21"], fmt2)
box(xsB[0] + 0.5, Y1 + iL * RH + 0.15, 2 * CW - 1.0, RH - 0.3)                 # linear diffusion on DLPFC and MERFISH
key_glyph_right(W, 0.25, "linear diffusion")
XK = XBE + 4.3                                    # keys column (row 1, right of B)
text(XK, Y1 - 2.0, "STARmap not shown:\nfewer than 2000 cells", ha="left", va="bottom", linespacing=1.15)
YK = Y1 + 15.0
cax1 = axes_mm(XK, YK, 30.0, 2.5)
cb1 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.VAR, norm=plt.Normalize(0, 0.5)), cax=cax1, orientation="horizontal", ticks=[0, 0.25, 0.5])
cb1.ax.set_xticklabels(["0", "0.25", "0.5"]); cb1.outline.set_linewidth(0.5); cb1.ax.tick_params(**TICK)
cb1.set_label("ARI range, A and B", labelpad=3)
cb1.ax.plot([0.03, 0.03], [0, 1], color=S.INK, lw=1.0, solid_capstyle="butt")
text(XK + 0.03 / 0.5 * 30.0 - 0.3, YK - 2.0, "0.03: typical gap\nbetween methods", ha="left", va="bottom", linespacing=1.15)
YK2 = YK + 19.0
cax2 = axes_mm(XK, YK2, 30.0, 2.5)
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.SIGNED, norm=plt.Normalize(-1, 1)), cax=cax2, orientation="horizontal", ticks=[-1, 0, 1])
cb2.ax.set_xticklabels(["−1", "0", "1"]); cb2.outline.set_linewidth(0.5); cb2.ax.tick_params(**TICK)
cb2.set_label("Spearman ρ, C", labelpad=3)

# ------------------------------------------------------------------ row 2: C, E (same rows) and D
letter(0, Y2T, "C"); title(4.5, Y2T + 0.25, "Likelihood vs ARI")
rowlabels(Y2, order)
xsC, wsC = heat(XA, Y2, C, S.SIGNED, -1.0, 1.0, [0, 1, 2, 3, 4, 5], [HEAD[c] for c in DS] + ["All\nn = 24"], fmt2)
box(xsC[0] + 0.5, Y2 + 0.15, 2 * CW - 1.0, n * RH - 0.3)                      # the two cortex datasets
key_glyph_right(XAE, Y2T + 0.25, "cortex")
# E: best-likelihood fit minus the mean single start, per method, in the shared row order
Ev = Eg.reindex(order)
letter(XLB, Y2T, "D"); title(XLB + 4.5, Y2T + 0.25, "Best of 20\nby likelihood", linespacing=1.1)
XE0, XE1 = XB + 0.3, XB + 27.5
axE = axes_mm(XE0, Y2, XE1 - XE0, n * RH)
axE.barh(range(n), Ev.values, height=0.62, color=[S.UP if v > 0 else S.DOWN for v in Ev.values], lw=0, zorder=2)
axE.axvline(0, color=S.INK, lw=0.5, zorder=3)
axE.set_ylim(n - 0.5, -0.5); axE.set_yticks([]); axE.spines["left"].set_visible(False)
axE.spines["bottom"].set_visible(False); axE.spines["top"].set_visible(True)   # axis line on top, with the tick labels
axE.set_xlim(-0.07, 0.07); axE.set_xticks([-0.05, 0, 0.05], ["−0.05", "0", "0.05"])
axE.xaxis.tick_top(); axE.xaxis.set_label_position("top")
axE.grid(axis="x", color=S.GRID, lw=0.25); axE.set_axisbelow(True); axE.tick_params(**TICK)
axE.set_xlabel("Best-likelihood fit\nminus mean start", labelpad=4.5, linespacing=1.15)

# D: range per embedding by dataset (box and strip, datasets in rows)
XD = XE1 + 4.5
letter(XD, Y2T, "E"); title(XD + 4.5, Y2T + 0.25, "Range per embedding")
NE = {c: int((LT.dataset == c).sum()) for c in DS}; NE["all"] = len(LT)
yD = [0, 1, 2, 3, 4, 5.15]                        # "All" after a small gap, as in the heat maps
YD0, HDm = Y2T + 5.8, 43.5
XD0 = XD + 2.1 + max(tw(DSN[c]) for c in DS) + 0.7
axD = axes_mm(XD0, YD0, W - 1.0 - XD0, HDm)
axD.set_ylim(yD[-1] + 0.6, -0.6); axD.set_xlim(-0.015, 0.62)
rng_ = np.random.default_rng(0)
for j, c in enumerate(COLS):
    g = LT if c == "all" else LT[LT.dataset == c]
    y = yD[j] + rng_.uniform(-0.28, 0.28, len(g))
    axD.scatter(g.rng, y, s=4, color=[S.tint(S.FAMILY[m], 0.6) for m in g.method], lw=0, zorder=2)
    q1, q2, q3 = np.percentile(g.rng, [25, 50, 75]); bh = 0.46
    axD.add_patch(Rectangle((q1, yD[j] - bh / 2), q3 - q1, bh, fill=False, ec=S.INK, lw=0.6, zorder=3))
    axD.plot([q2, q2], [yD[j] - bh / 2, yD[j] + bh / 2], color=S.INK, lw=1.0, zorder=3, solid_capstyle="butt")
axD.set_yticks(yD, [f"{DSN[c]}\nn = {NE[c]}" for c in DS] + [f"All\nn = {NE['all']}"])
axD.tick_params(**TICK)
for t in axD.get_yticklabels(): t.set_linespacing(1.0)
axD.set_xticks([0, 0.2, 0.4, 0.6], ["0", "0.2", "0.4", "0.6"])
axD.spines["left"].set_visible(False)
axD.grid(axis="x", color=S.GRID, lw=0.25); axD.set_axisbelow(True)
axD.set_xlabel("ARI range", labelpad=3)
family_key(XD + 0.5, YD0 + HDm + 10.0, ncol=1)

out_dir = os.path.join(ROOT, "docs", "figures")
S.save(fig, os.path.join(out_dir, "nar_fig2_robust_v10"))
print("canvas", W, "x", H, "mm content; row 2 cells end at", round(Y2 + n * RH, 2))
