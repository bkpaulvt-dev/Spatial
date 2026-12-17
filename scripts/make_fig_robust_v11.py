"""Figure 2 of manuscript V11 (variance of the clustering step): copy of scripts/make_fig_robust_v10.py with figstyle_v11. Data, numbers
(asserted against results/v8_fig2_numbers.json and results/v9_fig2_numbers.json), panels, row order and colours are those of V10.
V11 drawing changes only:
  V10-F2-1, F2-5  C: the cortex box is drawn 0.5 mm outside the cell edges on top and bottom and on the cell edges at the sides, and the
          two boxed columns (DLPFC, STARmap; shared by A and C) are 1 mm wider (10 mm), so every value keeps >= 1 mm to the box line
          and no cell colour shows outside the box.
  V9-G9   1 mm between box line and boxed values in A and B too: the HiSTaR row and the linear diffusion row of A and B have 0.6 mm
          of white above and below, and their boxes sit 0.5 mm outside the cells.
  F2-4, V9-G6  the three swatch keys at the panel tops ("largest range", "linear diffusion", "cortex") are gone; the C box carries
          its label "Cortex" 1 mm below the box; the A and B boxes are named by their own row and column labels (no free side within
          1 mm of these interior cells); the legend explains all three boxes.
  V9-G10  the PuOr colour bar of C is under C ("Spearman ρ", left of the bar); the OrRd bar stays beside B.
  V9-G7   bar title "ARI range in A and B" (no comma); PuOr bar title "Spearman ρ".
  V10-F2-2 E: x limits −0.01 to 0.62 (the dots at 0.60 no longer sit on the axis end).
  V10-G2  panel letters A and C at x = 1.0 mm, A and B at y = 0.9 mm (as Figure 1); a white page rectangle fixes the page.
Height 156 mm (V10 148): the colour bar row under C and the four 0.6 mm gaps.
python scripts/make_fig_robust_v11.py -> docs/figures/nar_fig_robust_v11.pdf|png"""
import json, os, sys
import numpy as np, pandas as pd
from itertools import combinations
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import make_figures_nar as F           # data helpers only (load_mclust_seed, ranges); it sets its own rcParams on import
import matplotlib
matplotlib.rcdefaults()
import figstyle_v11 as S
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
RH = 3.55                                         # row pitch (mm), as V10
RG = 0.6                                          # V11: white gap above and below the boxed rows of A and B (HiSTaR, linear diffusion)
BOXOUT = 0.5                                      # V11: boxes 0.5 mm outside the cells (top and bottom; sides where a gap allows)
CWS_AC = [10.0, 10.0, 9.0, 9.0, 9.0]              # V11: the two cortex columns (boxed in C) 1 mm wider (V10-F2-1)
CWS_B = [9.0, 9.0, 9.0, 9.0]
GAP, CWA = 1.5, 9.0                               # gap before "All", "All" column
XLAB, XBAR = 21.2, 23.2                           # row labels end at XLAB; family bar XBAR..XBAR+1.5
XA = 25.7                                         # left edge of the A and C heat maps
XAE = XA + sum(CWS_AC) + GAP + CWA                # right edge of A and C (83.2)
XB = XAE + 4.5                                    # left edge of B and of D's axes area
XLB = XB - 1.5                                    # letters of B and D
XBE = XB + sum(CWS_B) + GAP + CWA                 # right edge of B (134.2)
HDR = 21.5                                        # title line + rotated headers above the cells (each row)
n_rows = len(order)
GAPROWS = {order.index("histar"), order.index("linear_diffusion")}
# top of each row in row 1 (A, B): 0.6 mm extra above and below each boxed row
OFF1 = np.cumsum([0.0] + [RG * ((i in GAPROWS) + (i + 1 in GAPROWS)) for i in range(n_rows - 1)])
Y1 = HDR
ROW1 = [Y1 + i * RH + OFF1[i] for i in range(n_rows)]
Y1E = ROW1[-1] + RH                               # bottom of row 1's cells
Y2T = Y1E + 3.5; Y2 = Y2T + HDR
ROW2 = [Y2 + i * RH for i in range(n_rows)]
Y2E = ROW2[-1] + RH
CBY = Y2E + BOXOUT + 0.21 + 1.0                   # top of the "Cortex" label and of the PuOr bar row (1 mm below the box line)
W, H = 170.0, round(CBY + 2.0 + 1.5 + 2.3 + 0.6, 1)    # bar 2.0 mm, tick labels 1.5 mm below it
fig = S.figure(H, W); fig.set_dpi(600)                   # text widths (tw) at print resolution
ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.set_axis_off()
for sp in ov.spines.values(): sp.set_visible(False)
ov.add_patch(Rectangle((0, 0), W, H, fc="white", ec="none", zorder=-10))   # V11: full page, so the saved size and letter places are fixed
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


def letter(x, y, s):                              # V11: top-left corner exactly at (x, y); the 1 mm save margin holds the glyph
    text(x, y, s, fontsize=S.PT_LETTER, fontweight="bold", ha="left", va="top")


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


def colx(x0, widths):
    xs, x = [], x0
    for w_ in widths:
        xs.append(x); x += w_
    xs.append(x + GAP); return xs, list(widths) + [CWA]


def heat(x0, rows, M, cmap, vmin, vmax, cols, heads, fmt, widths):
    xs, ws = colx(x0, widths)
    for i in range(n_rows):
        for j, c in enumerate(cols):
            v = M[i, c]; yt = rows[i]
            if np.isnan(v):
                fc, lab, col = S.NA, "n.a.", S.INK
            else:
                fc = cmap((v - vmin) / (vmax - vmin)); lab = fmt(v); col = S.text_on(fc)
            rect(xs[j], yt, ws[j], RH, fc=fc, ec="white", lw=0.6)
            text(xs[j] + ws[j] / 2, yt + RH / 2, lab, ha="center", va="center_baseline", color=col,
                 fontweight="bold" if j == len(cols) - 1 else "normal", gid="cellval")
    for j, h_ in enumerate(heads):                # headers turned by 90 degrees (dataset, then n), 2 mm above the cells
        text(xs[j] + ws[j] / 2, rows[0] - 2.0, h_, ha="center", va="bottom", rotation=90, multialignment="left", linespacing=1.15,
             gid="header")
    return xs, ws


def rowlabels(rows, methods, xr=XLAB, xb=XBAR):
    for i, m in enumerate(methods):
        text(xr, rows[i] + RH / 2, S.LAB[m], ha="right", va="center_baseline")
        rect(xb, rows[i], 1.5, RH, fc=S.FAMILY[m], lw=0)


def hbar(x, y, w, cmap, vmin, vmax, ticks, labels, h=2.0):
    """Horizontal colour bar with its top-left corner at (x, y) mm; tick labels 1.5 mm below the bar."""
    cax = axes_mm(x, y, w, h)
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin, vmax)), cax=cax, orientation="horizontal", ticks=ticks)
    cb.ax.set_xticklabels(labels); cb.outline.set_linewidth(0.5); cb.ax.tick_params(length=0, pad=1.5 * 72 / 25.4)
    return cb


HEAD = {c: f"{DSN[c]}\nn = {NS[c]}" for c in DS}
# ------------------------------------------------------------------ row 1: A and B (one set of row labels), keys at the right
letter(0, 0, "A"); title(4.5, 0.25, "20 single-start fits")
rowlabels(ROW1, order)
xsA, wsA = heat(XA, ROW1, A, S.VAR, 0.0, 0.5, [0, 1, 2, 3, 4, 5], [HEAD[c] for c in DS] + ["All\nn = 24"], fmt2, CWS_AC)
box(xsA[1], ROW1[iH] - BOXOUT, wsA[1], RH + 2 * BOXOUT)                       # HiSTaR on STARmap (on the cell sides, 0.5 mm out)
letter(XLB, 0, "B"); title(XLB + 4.5, 0.25, "R mclust with 10 seeds")   # V11 (V9-G7): no comma in titles
xsB, wsB = heat(XB, ROW1, B, S.VAR, 0.0, 0.5, [0, 2, 3, 4, 5], [HEAD[c] for c in ["dlpfc", "merfish", "brca", "stereo"]] + ["All\nn = 21"], fmt2, CWS_B)
box(xsB[0] - BOXOUT, ROW1[iL] - BOXOUT, wsB[0] + wsB[1] + 2 * BOXOUT, RH + 2 * BOXOUT)   # linear diffusion on DLPFC and MERFISH
XK = min(XBE + 4.3, W - 0.2 - max(tw("STARmap not shown:"), tw("fewer than 2000 cells")))   # keys column (row 1, right of B), inside the page
text(XK, Y1 - 2.0, "STARmap not shown:\nfewer than 2000 cells", ha="left", va="bottom", linespacing=1.15)
YK = Y1 + 15.0
CBW1 = min(30.0, W - 0.3 - XK - tw("0.5") / 2)   # V11: the "0.5" tick label stays inside the page
cax1 = axes_mm(XK, YK, CBW1, 2.5)
cb1 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.VAR, norm=plt.Normalize(0, 0.5)), cax=cax1, orientation="horizontal", ticks=[0, 0.25, 0.5])
cb1.ax.set_xticklabels(["0", "0.25", "0.5"]); cb1.outline.set_linewidth(0.5); cb1.ax.tick_params(**TICK)
cb1.set_label("ARI range in A and B", labelpad=3)
cb1.ax.plot([0.03, 0.03], [0, 1], color=S.INK, lw=1.0, solid_capstyle="butt")
text(XK + 0.03 / 0.5 * CBW1 - 0.3, YK - 2.0, "0.03: typical gap\nbetween methods", ha="left", va="bottom", linespacing=1.15)

# ------------------------------------------------------------------ row 2: C, D (same rows) and E
letter(0, Y2T, "C"); title(4.5, Y2T + 0.25, "Likelihood vs ARI")
rowlabels(ROW2, order)
xsC, wsC = heat(XA, ROW2, C, S.SIGNED, -1.0, 1.0, [0, 1, 2, 3, 4, 5], [HEAD[c] for c in DS] + ["All\nn = 24"], fmt2, CWS_AC)
xC0, xC1 = xsC[0], xsC[1] + wsC[1]
box(xC0, Y2 - BOXOUT, xC1 - xC0, n_rows * RH + 2 * BOXOUT)                  # the two cortex datasets (V10-F2-1)
text((xC0 + xC1) / 2, CBY, "Cortex", ha="center", va="top")                   # V11 (F2-4): the box label, 1 mm below the box
# PuOr colour bar under C (V9-G10), its title at its left
XCB1 = XAE; XCB0 = XCB1 - 21.0
hbar(XCB0, CBY, XCB1 - XCB0, S.SIGNED, -1, 1, [-1, 0, 1], ["−1", "0", "1"])
text(XCB0 - 2.0, CBY + 1.0, "Spearman ρ", ha="right", va="center_baseline")
# D: best-likelihood fit minus the mean single start, per method, in the shared row order
Ev = Eg.reindex(order)
letter(XLB, Y2T, "D"); title(XLB + 4.5, Y2T + 0.25, "Best of 20\nby likelihood", linespacing=1.1)
XE0, XE1 = XB + 0.3, XB + 27.5
axE = axes_mm(XE0, Y2, XE1 - XE0, n_rows * RH)
axE.barh(range(n_rows), Ev.values, height=0.62, color=[S.UP if v > 0 else S.DOWN for v in Ev.values], lw=0, zorder=2)
axE.axvline(0, color=S.INK, lw=0.5, zorder=3)
axE.set_ylim(n_rows - 0.5, -0.5); axE.set_yticks([]); axE.spines["left"].set_visible(False)
axE.spines["bottom"].set_visible(False); axE.spines["top"].set_visible(True)   # axis line on top, with the tick labels
axE.set_xlim(-0.07, 0.07); axE.set_xticks([-0.05, 0, 0.05], ["−0.05", "0", "0.05"])
axE.xaxis.tick_top(); axE.xaxis.set_label_position("top")
axE.grid(axis="x", color=S.GRID, lw=0.25); axE.set_axisbelow(True); axE.tick_params(**TICK)
axE.set_xlabel("Best-likelihood fit\nminus mean start", labelpad=4.5, linespacing=1.15)

# E: range per embedding by dataset (box and strip, datasets in rows)
XD = XE1 + 4.5
letter(XD, Y2T, "E"); title(XD + 4.5, Y2T + 0.25, "Range per embedding")
NE = {c: int((LT.dataset == c).sum()) for c in DS}; NE["all"] = len(LT)
yD = [0, 1, 2, 3, 4, 5.15]                        # "All" after a small gap, as in the heat maps
YD0, HDm = Y2T + 5.8, 43.5
XD0 = XD + 2.1 + max(tw(DSN[c]) for c in DS) + 0.7
axD = axes_mm(XD0, YD0, W - 1.6 - XD0, HDm)      # V11: the "0.6" tick label stays inside the page
axD.set_ylim(yD[-1] + 0.6, -0.6); axD.set_xlim(-0.01, 0.62)              # V11 (V10-F2-2)
rng_ = np.random.default_rng(0)
for j, c in enumerate(COLS):
    g = LT if c == "all" else LT[LT.dataset == c]
    y = yD[j] + rng_.uniform(-0.28, 0.28, len(g))
    axD.scatter(g.rng, y, s=4, color=[S.tint(S.FAMILY[m], 0.6) for m in g.method], lw=0, zorder=2, clip_on=False)
    q1, q2, q3 = np.percentile(g.rng, [25, 50, 75]); bh = 0.46
    axD.add_patch(Rectangle((q1, yD[j] - bh / 2), q3 - q1, bh, fill=False, ec=S.INK, lw=0.6, zorder=3))
    axD.plot([q2, q2], [yD[j] - bh / 2, yD[j] + bh / 2], color=S.INK, lw=1.0, zorder=3, solid_capstyle="butt")
assert LT.rng.min() >= -0.01 and LT.rng.max() <= 0.62
axD.set_yticks(yD, [f"{DSN[c]}\nn = {NE[c]}" for c in DS] + [f"All\nn = {NE['all']}"])
axD.tick_params(**TICK)
for t in axD.get_yticklabels(): t.set_linespacing(1.0)
axD.set_xticks([0, 0.2, 0.4, 0.6], ["0", "0.2", "0.4", "0.6"])
axD.spines["left"].set_visible(False)
axD.grid(axis="x", color=S.GRID, lw=0.25); axD.set_axisbelow(True)
axD.set_xlabel("ARI range", labelpad=3)
family_key(XD + 0.5, YD0 + HDm + 10.0, ncol=1)

# ------------------------------------------------------------------ checks: text size, padding of the boxes, nothing off the page
fig.canvas.draw()
small = [t.get_text() for t in fig.findobj(plt.Text) if t.get_text().strip() and t.get_fontsize() < S.PT_LABEL]
assert not small, small
pxmm = fig.dpi / 25.4
def ink_mm(t):
    bb = t.get_window_extent(REN); return bb.x0 / pxmm, (fig.bbox.height - bb.y1) / pxmm, bb.x1 / pxmm, (fig.bbox.height - bb.y0) / pxmm
LWH = 1.2 * 25.4 / 72 / 2                         # half the box line
boxes = {"A": (xsA[1], ROW1[iH] - BOXOUT, xsA[1] + wsA[1], ROW1[iH] + RH + BOXOUT),
         "B": (xsB[0] - BOXOUT, ROW1[iL] - BOXOUT, xsB[1] + wsB[1] + BOXOUT, ROW1[iL] + RH + BOXOUT),
         "C": (xC0, Y2 - BOXOUT, xC1, Y2E + BOXOUT)}
cells = [t for t in ov.texts if t.get_gid() == "cellval"]
for k, (x0, y0, x1, y1) in boxes.items():
    inside, outside = [], []
    for t in cells:
        a = ink_mm(t); cx = (a[0] + a[2]) / 2
        cy = H - t.get_position()[1]              # va="center_baseline": the digits' ink (cap height 2.02 mm at 8 pt) is centred here
        ix0, ix1, iy0, iy1 = a[0], a[2], cy - 1.01, cy + 1.01
        if x0 < cx < x1 and y0 < cy < y1:
            inside.append(min(ix0 - x0, x1 - ix1, iy0 - y0, y1 - iy1) - LWH)
        else:
            dx = max(x0 - ix1, ix0 - x1, 0); dy = max(y0 - iy1, iy0 - y1, 0)
            if dx < 3 and dy < 3: outside.append(np.hypot(dx, dy) - LWH if (dx > 0 and dy > 0) else max(dx, dy) - LWH)
    print(f"box {k}: smallest padding inside {min(inside):.2f} mm (n = {len(inside)}), nearest outside value {min(outside):.2f} mm")
bbf = fig.get_tightbbox(REN)
print("tight bbox (mm):", round(bbf.x0 * 25.4, 2), round(bbf.y0 * 25.4, 2), round(bbf.x1 * 25.4, 2), round(bbf.y1 * 25.4, 2), "page", W, H)

out_dir = os.path.join(ROOT, "docs", "figures")
S.save(fig, os.path.join(out_dir, "nar_fig_robust_v11"))
print("canvas", W, "x", H, "mm content; row 2 cells end at", round(Y2E, 2))
