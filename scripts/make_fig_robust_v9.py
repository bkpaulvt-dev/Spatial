"""Figure 2 of manuscript V9 (variance of the clustering step), redrawn per the V8 to-do PDF with scripts/figstyle_v9.py.

Layout: 183 mm of content + the 1 mm margin of S.save = 185 mm. Every element is placed in mm on one overlay axes, so the gaps the
to-do asks for (NG-8 cells >= 9 mm, NG-10 >= 2 mm between text and marks, F2-N1 box 0.5 mm inside the cell edges) are explicit.
Horizontal two-line headers (F2-N5) need about 14.5 mm per dataset column ("STARmap" and "MERFISH" are 12.5 mm wide at 8 pt), so
three heat maps no longer fit in one row: A and B share the first row, C and the new panel E the second, the new panel D the third.
B drops the STARmap column (all n.a.: fewer than 2000 cells, no seed variation); its "All" column already excluded STARmap in V8.
(A) mean ARI range over 20 single-start fits; (B) R mclust seed range; (C) median Spearman rho (log-likelihood vs ARI);
(D) ARI range per embedding by dataset (box and strip); (E) best-likelihood fit minus mean single start, per method, sorted.
Same inputs as scripts/make_fig_robust_v8.py; asserts the numbers of results/v8_fig2_numbers.json and writes the new ones to
results/v9_fig2_numbers.json.
python scripts/make_fig_robust_v9.py"""
import json, os, sys
import numpy as np, pandas as pd
from itertools import combinations
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import make_figures_nar as F           # data helpers only (load_mclust_seed, ranges); it sets its own rcParams on import
import matplotlib
matplotlib.rcdefaults()
import figstyle_v9 as S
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

# ------------------------------------------------------------------ canvas in mm (content 183 mm; S.save adds 1 mm per side)
W, H = 183.0, 192.0
fig = S.figure(H, W)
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


def title(x, y, s):                                # left-aligned, 4.5 mm right of the panel letter
    text(x, y, s, fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top")


def family_key(x_mm, y_mm, ncol=3):
    """S.family_key with a 2 mm gap between swatch and text (NG-10; the shared helper uses 0.5 em = 1.4 mm)."""
    hs = [Rectangle((0, 0), 1, 1, color=c, lw=0) for c in (S.DEEP, S.STAT, S.FREE)]
    em = S.PT_LABEL * 25.4 / 72
    return fig.legend(hs, [S.FNAME[c] for c in (S.DEEP, S.STAT, S.FREE)], loc="upper left", bbox_to_anchor=(x_mm / W, 1 - y_mm / H),
                      ncol=ncol, fontsize=S.PT_LABEL, handlelength=2.5 / em, handleheight=2.5 / em, handletextpad=2.0 / em,
                      columnspacing=4.0 / em, borderaxespad=0, borderpad=0, frameon=False)


def fmt2(v, zero_plain=True):
    s = f"{v:.2f}"
    if zero_plain and abs(v) < 0.005: s = "0.00"
    return s.replace("-", "−")


RH = 3.9                                          # row pitch (mm)
CW, GAP, CWA = 14.5, 1.5, 9.0                     # dataset column, gap before "All", "All" column
XLAB, XBAR = 21.2, 23.2                           # row labels end at XLAB; family bar XBAR..XBAR+1.5
XA = 25.7                                         # left edge of the A and C heat maps
XB = 111.7                                        # left edge of B; E's labels start here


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
    for j, h_ in enumerate(heads):                # horizontal two-line headers, 2 mm above the cells
        text(xs[j] + ws[j] / 2, y0 - 2.0, h_, ha="center", va="bottom", linespacing=1.15)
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
# ------------------------------------------------------------------ row 1: A and B
Y1 = 14.0
XLB = XB - 1.5                                    # letters of B and E
letter(0, 0, "A"); title(4.5, 0.25, "20 single-start fits")
rowlabels(Y1, order)
xsA, wsA = heat(XA, Y1, A, S.VAR, 0.0, 0.5, [0, 1, 2, 3, 4, 5], [HEAD[c] for c in DS] + ["All\nn = 24"], fmt2)
box(xsA[1] + 0.5, Y1 + iH * RH + 0.15, CW - 1.0, RH - 0.3)                     # HiSTaR on STARmap
key_glyph_right(xsA[-1] + CWA - 2.5, 0.25, "largest range")
letter(XLB, 0, "B"); title(XLB + 4.5, 0.25, "R mclust, 10 seeds")
xsB, wsB = heat(XB, Y1, B, S.VAR, 0.0, 0.5, [0, 2, 3, 4, 5], [HEAD[c] for c in ["dlpfc", "merfish", "brca", "stereo"]] + ["All\nn = 21"], fmt2)
box(xsB[0] + 0.5, Y1 + iL * RH + 0.15, 2 * CW - 1.0, RH - 0.3)                 # linear diffusion on DLPFC and MERFISH
key_glyph_right(xsB[-1] + CWA, 0.25, "linear diffusion")
text(XB, Y1 + n * RH + 2.0, "STARmap not shown: fewer than 2000 cells", ha="left", va="top")

# ------------------------------------------------------------------ row 2: C and E
Y2T = 75.5; Y2 = Y2T + 17.5
letter(0, Y2T, "C"); title(4.5, Y2T + 0.25, "Likelihood vs ARI")
rowlabels(Y2, order)
xsC, wsC = heat(XA, Y2, C, S.SIGNED, -1.0, 1.0, [0, 1, 2, 3, 4, 5], [HEAD[c] for c in DS] + ["All\nn = 24"], fmt2)
box(xsC[0] + 0.5, Y2 + 0.15, 2 * CW - 1.0, n * RH - 0.3)                      # the two cortex datasets
text(xsC[0] + CW, Y2T + 5.0, "cortex", ha="center", va="top")                  # above the two boxed columns (over their headers)
# E: best-likelihood fit minus the mean single start, per method, sorted
Eg = LT.groupby("method").gain.mean().sort_values(ascending=False)
letter(XLB, Y2T, "E"); title(XLB + 4.5, Y2T + 0.25, "Best of 20 by likelihood")
XEL, XEB, XE0, XE1 = XB + 20.5, XB + 22.5, XB + 25.5, W - 1.5
for i, m in enumerate(Eg.index):
    text(XEL, Y2 + i * RH + RH / 2, S.LAB[m], ha="right", va="center_baseline")
    rect(XEB, Y2 + i * RH, 1.5, RH, fc=S.FAMILY[m], lw=0)
axE = axes_mm(XE0, Y2, XE1 - XE0, n * RH)
axE.barh(range(n), Eg.values, height=0.62, color=[S.UP if v > 0 else S.DOWN for v in Eg.values], lw=0, zorder=2)
axE.axvline(0, color=S.INK, lw=0.5, zorder=3)
axE.set_ylim(n - 0.5, -0.5); axE.set_yticks([]); axE.spines["left"].set_visible(False)
axE.set_xlim(-0.07, 0.07); axE.set_xticks([-0.05, 0, 0.05], ["−0.05", "0", "0.05"])
axE.grid(axis="x", color=S.GRID, lw=0.25); axE.set_axisbelow(True); axE.tick_params(**TICK)
axE.set_xlabel("Best-likelihood fit minus mean start", labelpad=3)

# ------------------------------------------------------------------ row 3: D (aligned with the columns of C) and the keys
Y3T = Y2 + n * RH + 3.5; Y3 = Y3T + 6.0; HD = 20.0
letter(0, Y3T, "D"); title(4.5, Y3T + 0.25, "Range per embedding")
axD = axes_mm(XA, Y3, xsC[-1] + CWA - XA, HD)
axD.set_xlim(XA, xsC[-1] + CWA); axD.set_ylim(-0.015, 0.62)
rng_ = np.random.default_rng(0)
cent = [x + w / 2 for x, w in zip(xsC, wsC)]
for j, c in enumerate(COLS):
    g = LT if c == "all" else LT[LT.dataset == c]
    half = 2.5 if c == "all" else 3.5; bw = 5.0 if c == "all" else 6.0
    x = cent[j] + rng_.uniform(-half, half, len(g))
    axD.scatter(x, g.rng, s=4, color=[S.tint(S.FAMILY[m], 0.6) for m in g.method], lw=0, zorder=2)
    q1, q2, q3 = np.percentile(g.rng, [25, 50, 75])
    axD.add_patch(Rectangle((cent[j] - bw / 2, q1), bw, q3 - q1, fill=False, ec=S.INK, lw=0.6, zorder=3))
    axD.plot([cent[j] - bw / 2, cent[j] + bw / 2], [q2, q2], color=S.INK, lw=1.0, zorder=3, solid_capstyle="butt")
NE = {c: int((LT.dataset == c).sum()) for c in DS}; NE["all"] = len(LT)
axD.set_xticks(cent, [f"{DSN[c]}\nn = {NE[c]}" for c in DS] + [f"All\nn = {NE['all']}"]); axD.tick_params(**TICK)
axD.set_yticks([0, 0.2, 0.4, 0.6], ["0", "0.2", "0.4", "0.6"])
axD.spines["bottom"].set_visible(False)
axD.grid(axis="y", color=S.GRID, lw=0.25); axD.set_axisbelow(True)
axD.set_ylabel("ARI range", labelpad=3)
# colour bars and family key (right of D)
XK, YK = XB + 2.0, Y3 + 6.0
cax1 = axes_mm(XK, YK, 36.0, 2.5)
cb1 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.VAR, norm=plt.Normalize(0, 0.5)), cax=cax1, orientation="horizontal", ticks=[0, 0.25, 0.5])
cb1.ax.set_xticklabels(["0", "0.25", "0.5"]); cb1.outline.set_linewidth(0.5); cb1.ax.tick_params(**TICK)
cb1.set_label("ARI range, A and B", labelpad=3)
cb1.ax.plot([0.03, 0.03], [0, 1], color=S.INK, lw=1.0, solid_capstyle="butt")
text(XK + 0.03 / 0.5 * 36.0 - 0.3, YK - 2.0, "0.03: typical gap between methods", ha="left", va="bottom")
cax2 = axes_mm(XK + 46.0, YK, 21.0, 2.5)
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.SIGNED, norm=plt.Normalize(-1, 1)), cax=cax2, orientation="horizontal", ticks=[-1, 0, 1])
cb2.ax.set_xticklabels(["−1", "0", "1"]); cb2.outline.set_linewidth(0.5); cb2.ax.tick_params(**TICK)
cb2.set_label("Spearman ρ, C", labelpad=3)
family_key(4.5, Y3 + HD + 10.5, ncol=3)

out_dir = os.path.join(ROOT, "docs", "figures")
S.save(fig, os.path.join(out_dir, "nar_fig2_robust_v9"))

# ------------------------------------------------------------------ numbers for the text (new panels)
dmed = {c: float(LT[LT.dataset == c].rng.median()) for c in DS}
new = dict(v8_numbers_reproduced=True,
           D_median_range=dmed, D_median_range_all=float(LT.rng.median()), D_max_range=float(LT.rng.max()),
           D_max_range_at=LT.loc[LT.rng.idxmax(), ["method", "dataset", "slice"]].to_dict(),
           D_n_range_above_0p03=int((LT.rng > 0.03).sum()), D_n=len(LT),
           E_gain_by_method={m: float(v) for m, v in Eg.items()}, E_gain_mean_all=float(LT.gain.mean()),
           E_n_methods_positive=int((Eg > 0).sum()), E_n_embeddings_positive=int((LT.gain > 0).sum()),
           E_n_embeddings_negative=int((LT.gain < 0).sum()))
json.dump(new, open(R("v9_fig2_numbers.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in new.items() if k != "E_gain_by_method"}, indent=1))
