"""Supplementary Figures S1 (sensitivity), S2 (initialisation experiment) and S4 (boundary spots) of manuscript V11: copy of
scripts/make_figS_v10.py with figstyle_v11. Data, sizes, colours and markers are those of V10. V11 drawing changes only:
  S9-1   S2: the best-likelihood diamond is drawn on top of the R mclust circle (V10 drew the circle on top, so a diamond under a
         circle read as a filled dot).
  V9-G6/G7 keys and axis titles in sentence case without commas or semicolons: S1 key "Linear diffusion in A to D and AnisoST in E";
         S1 axis titles "Diffusion steps T", "Neighbours k", "Step size α", "Edge-scale quantile q (AnisoST)"; S2 key "R mclust default
         (brain datasets)" (R mclust was run on DLPFC, STARmap and MERFISH, the three brain datasets).
  V10-G2 panel letters: first-row letters with their top at the top margin (as Figure 1); S4's first-column letter at x = 1.0 mm.
         S1 and S2 keep their letters above their own panel columns: the row labels at the left serve all panels.
Asserts the numbers of results/v8_figS_numbers.json and results/v9_figS_numbers.json; writes no numbers file.
python scripts/make_figS_v11.py -> docs/figures/nar_figS_sensitivity_v11, nar_figS_lottery_v11, nar_figS_boundary_v11 (.pdf/.png)"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v11 as S
plt = S.plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.legend_handler import HandlerTuple
S.setup()
R = lambda f: os.path.join(ROOT, "results", f); FIGD = os.path.join(ROOT, "docs", "figures")
EM = S.PT_LABEL * 25.4 / 72                          # 1 em at 8 pt, in mm
TICK = dict(length=0, pad=6)                         # no tick marks; labels 2 mm from the axis line (NG-10)
out = {}


class Canvas:
    """Figure of W x H mm of content (S.save adds the 1 mm margin) with an overlay axes in mm, y measured from the top."""

    def __init__(self, W, H):
        self.W, self.H = W, H
        self.fig = S.figure(H, W)
        ov = self.fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.set_axis_off()
        for sp in ov.spines.values(): sp.set_visible(False)
        self.ov = ov

    def text(self, x, y, s, **kw):
        kw.setdefault("fontsize", S.PT_LABEL)
        return self.ov.text(x, self.H - y, s, **kw)

    def axes(self, x, y, w, h):
        ax = self.fig.add_axes([x / self.W, 1 - (y + h) / self.H, w / self.W, h / self.H]); ax.patch.set_alpha(0); return ax

    def letter(self, x, y, s):                      # V11: no 0.3 mm inset; the 1 mm save margin keeps the glyph inside the page
        self.text(x, y, s, fontsize=S.PT_LETTER, fontweight="bold", ha="left", va="top")

    def title(self, x, y, s, ha="left"):
        self.text(x, y, s, fontsize=S.PT_TITLE, fontweight="bold", ha=ha, va="top")

    def legend(self, handles, labels, x, y, ncol=1, **kw):
        kw.setdefault("handletextpad", 2.0 / EM)
        return self.fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(x / self.W, 1 - y / self.H), ncol=ncol,
                               fontsize=S.PT_LABEL, borderaxespad=0, borderpad=0, frameon=False, **kw)


def check_sizes(fig):
    fig.canvas.draw()
    small = [t.get_text() for t in fig.findobj(plt.Text) if t.get_text().strip() and t.get_fontsize() < S.PT_LABEL]
    assert not small, small


def shade(c, f):                                     # family colour darkened by f (mixed with black)
    from matplotlib.colors import to_rgb
    return tuple((1 - f) * v for v in to_rgb(c))


DONOR = {**{s: 1 for s in ("151507", "151508", "151509", "151510")}, **{s: 2 for s in ("151669", "151670", "151671", "151672")},
         **{s: 3 for s in ("151673", "151674", "151675", "151676")}}

# ================================================================ S1 sensitivity (12 DLPFC sections, all and per donor)
a = pd.read_json(R("anisost_main.jsonl"), lines=True); b = pd.read_json(R("dlpfc_main.jsonl"), lines=True)
parts = [a, b] + ([pd.read_json(R("baselines.jsonl"), lines=True).drop(columns="job")] if os.path.exists(R("baselines.jsonl")) else [])
d = pd.concat(parts, ignore_index=True); d["slice"] = d["slice"].astype(str)
hs = d[d.method == "histar"].assign(donor=lambda x: x.slice.map(DONOR))
w = pd.read_json(R("anisost_sweep.jsonl"), lines=True); w["slice"] = w["slice"].astype(str); w["donor"] = w.slice.map(DONOR)
w["param"] = w.method.str.split("=").str[0]; w["value"] = w.method.str.split("=").str[1].astype(float)
assert w.donor.notna().all() and hs.donor.notna().all() and w.groupby("method").size().eq(36).all()
params = ["steps", "k", "n_pcs", "alpha", "q"]; default = {"steps": 10, "q": 0.5, "k": 6, "n_pcs": 30, "alpha": 0.5}
xlab = {"steps": "Diffusion steps T", "q": "Edge-scale quantile q\n(AnisoST)", "k": "Neighbours k", "n_pcs": "Number of PCs",
        "alpha": "Step size α"}                       # V11: no commas (V9-G7)
xt = {"steps": [2, 5, 10, 20, 50], "k": [4, 6, 8, 12], "n_pcs": [15, 30, 50], "alpha": [0.25, 0.5, 0.75], "q": [0.2, 0.5, 0.8]}
ROWS = [("all", "All sections\n(n = 12)"), (1, "Donor 1\n(development)"), (2, "Donor 2"), (3, "Donor 3")]
cv = Canvas(170.0, 121.7)
XP0, PG, YP0, PH, RG = 27.0, 3.15, 6.2, 21.0, 3.5
TAIL, PWA = 11.6, 26.6                                # dashed HiSTaR tail right of E; width of panel A
PW = (cv.W - XP0 - TAIL - 4 * PG - PWA) / 4             # B to E (23.05 mm)
PX = [XP0] + [XP0 + PWA + PG + k * (PW + PG) for k in range(4)]   # left edges of A..E
PWS = [PWA] + [PW] * 4
YL0, YL1 = 0.45, 0.65
s1 = {}
for ir, (key, rlab) in enumerate(ROWS):
    sub = w if key == "all" else w[w.donor == key]
    hmean = float((hs if key == "all" else hs[hs.donor == key]).ARI.mean())
    y0 = YP0 + ir * (PH + RG)
    cv.text(XP0 - 8.0, y0 + PH / 2, rlab, ha="right", va="center", linespacing=1.15)
    s1[str(key)] = {"histar": hmean}
    for ic, p in enumerate(params):
        ax = cv.axes(PX[ic], y0, PWS[ic], PH)
        g = sub[sub.param == p].groupby("value").ARI.mean()
        s1[str(key)][p] = {str(k): float(v) for k, v in g.items()}
        ax.axhline(hmean, color=S.DEEP, lw=1.0, ls=(0, (3, 2)), zorder=1)
        ax.plot(g.index, g.values, color=S.FREE, lw=1.0, marker="o", ms=3.0, zorder=2)
        ax.plot([default[p]], [g.loc[default[p]]], "o", ms=5.5, mfc="white", mec=S.FREE, mew=1.0, zorder=3)
        if p == "steps":
            ax.set_xscale("log"); ax.minorticks_off()
        ax.set_xlim(*({"steps": (1.7, 60), "k": (3.3, 12.7), "n_pcs": (12, 53), "alpha": (0.2, 0.8), "q": (0.15, 0.85)}[p]))
        ax.set_xticks(xt[p], [str(v) for v in xt[p]] if ir == len(ROWS) - 1 else [])
        ax.set_ylim(YL0, YL1); ax.set_yticks([0.5, 0.6], ["0.5", "0.6"] if ic == 0 else [])
        ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True); ax.tick_params(**TICK)
        if ir == len(ROWS) - 1: ax.set_xlabel(xlab[p], labelpad=3, linespacing=1.15)
        if ir == 0: cv.letter(PX[ic] - 2.0, 0, "ABCDE"[ic])
        if ic == len(params) - 1:                   # dashed tail right of panel E carrying the label 1 mm above the line
            xr = PX[-1] + PW; yl = y0 + PH * (YL1 - hmean) / (YL1 - YL0)
            cv.ov.plot([xr, xr + TAIL], [cv.H - yl, cv.H - yl], color=S.DEEP, lw=1.0, ls=(0, (3, 2)), clip_on=False)
            cv.text(xr + 1.6, yl - 1.0, "HiSTaR", ha="left", va="bottom", color=S.DEEP)
cv.text(1.0, YP0 + 2 * (PH + RG) - RG / 2, "Mean ARI", rotation=90, ha="left", va="center")
lg = cv.legend([Line2D([], [], color=S.FREE, marker="o", ms=3.0, lw=1.0), Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=S.FREE, mew=1.0),
                Line2D([], [], color=S.DEEP, lw=1.0, ls=(0, (3, 2)))],
               ["Linear diffusion in A to D and AnisoST in E", "Default setting", "HiSTaR mean of the same sections"], XP0, 116.7, ncol=3,
               handlelength=6.0 / EM, columnspacing=4.0 / EM)
cv.fig.canvas.draw()                                  # V11: the longer first key entry; centre the key on the page (it would run past 172 mm)
wl = lg.get_window_extent().width / cv.fig.dpi / S.MM
lg.set_bbox_to_anchor(((cv.W - wl) / 2 / cv.W, 1 - 116.7 / cv.H), transform=cv.fig.transFigure)
assert wl <= cv.W, wl
check_sizes(cv.fig); S.save(cv.fig, os.path.join(FIGD, "nar_figS_sensitivity_v11")); plt.close(cv.fig)
out["S1"] = s1

# ================================================================ S2 initialisation experiment (methods in columns, sections in rows)
L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
DS0 = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
GN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH\n(Bregma)", "brca": "Breast", "stereo": "Stereo-seq"}
STAR = {"20180417_BZ5_control": "BZ5", "20180419_BZ9_control": "BZ9", "20180424_BZ14_control": "BZ14"}
SECN = lambda ds, s: STAR[s] if ds == "starmap" else (s.replace("-", "−") + " mm" if ds == "merfish" else
                                                      ("Block A1" if ds == "brca" else s.replace("_", " ")))
order_key = {"merfish": lambda s: -float(s), "stereo": lambda s: (float(s.split("_")[0][1:]), s)}
slices = {ds: sorted({str(r["slice"]) for r in L if r.get("dataset", "dlpfc") == ds}, key=order_key.get(ds, lambda s: s)) for ds in DS0}
M = pd.concat([pd.read_csv(f) for f in glob.glob(R("mclust_lottery_*.csv"))]); M["slice"] = M["slice"].astype(str)
base = M[M.kind == "base"].reset_index(drop=True)
assert set(base.dataset) == {"dlpfc", "starmap", "merfish"}
methods = ["histar", "graphst", "anisost"]
RP, GG = 3.6, 2.4                                    # row pitch, gap between datasets (mm)
ypos, k_ = {}, 0.0
for ds in DS0:
    for s in slices[ds]:
        ypos[(ds, s)] = k_; k_ += RP
    k_ += GG
HT = k_ - GG
cv = Canvas(170.0, 7.0 + HT + 16.5)
XG, XS, X0, PG2, Y0 = 16.0, 35.5, 38.0, 5.0, 7.0
PW2 = (cv.W - X0 - 2 * PG2) / 3                           # 40.7 mm (V9 44.5)
for ds in DS0:
    ys = [ypos[(ds, s)] for s in slices[ds]]
    cv.text(XG, Y0 + (min(ys) + max(ys) + RP) / 2, GN[ds], ha="right", va="center", linespacing=1.15)
    for s in slices[ds]:
        cv.text(XS, Y0 + ypos[(ds, s)] + RP / 2, SECN(ds, s), ha="right", va="center_baseline")
rj = np.random.default_rng(0)
s2 = {}
for i, m in enumerate(methods):
    fc = S.FAMILY[m]
    ax = cv.axes(X0 + i * (PW2 + PG2), Y0, PW2, HT)
    ax.set_ylim(HT, 0); ax.set_xlim(-0.03, 0.9)
    for r in L:
        if r["method"] != m: continue
        ds, s = r.get("dataset", "dlpfc"), str(r["slice"]); yc = ypos[(ds, s)] + RP / 2
        v = np.array([f["ARI"] for f in r["fits"]])
        ax.add_patch(Rectangle((v.min(), yc - 0.8), v.max() - v.min(), 1.6, color=S.tint(fc, 0.18), lw=0, zorder=1))
        ax.scatter(v, yc + rj.uniform(-0.55, 0.55, len(v)), s=6, color=S.tint(fc, 0.4), lw=0, zorder=2)
        ax.scatter(r["ARI_bestll"], yc, s=20, color=shade(fc, 0.35), marker="D", edgecolor="white", lw=0.5, zorder=5)   # V11: on top (S9-1)
        q = base[(base.dataset == ds) & (base.method == m) & (base.slice == s)]
        if len(q): ax.scatter(q.ARI.iloc[0], yc, s=24, facecolor="none", edgecolor=S.INK, lw=0.8, zorder=4)
        s2[f"{m}/{ds}/{s}"] = dict(range=float(v.max() - v.min()), best=float(r["ARI_bestll"]), rmclust=float(q.ARI.iloc[0]) if len(q) else None)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8], ["0", "0.2", "0.4", "0.6", "0.8"])
    ax.grid(axis="x", color=S.GRID, lw=0.25); ax.set_axisbelow(True); ax.tick_params(**TICK)
    ax.set_xlabel("ARI", labelpad=3)
    cv.letter(X0 + i * (PW2 + PG2) - 0.5, 0, "ABC"[i]); cv.title(X0 + i * (PW2 + PG2) + 4.0, 0.25, S.LAB[m])
red, navy = S.DEEP, S.FREE
H2 = [(Line2D([], [], ls="", marker="o", ms=3, mfc=S.tint(red, 0.4), mec="none"), Line2D([], [], ls="", marker="o", ms=3, mfc=S.tint(navy, 0.4), mec="none")),
      (Line2D([], [], ls="", marker="D", ms=4.5, mfc=shade(red, 0.35), mec="white", mew=0.5), Line2D([], [], ls="", marker="D", ms=4.5, mfc=shade(navy, 0.35), mec="white", mew=0.5)),
      Line2D([], [], ls="", marker="o", ms=5, mfc="none", mec=S.INK, mew=0.8)]
cv.legend(H2, ["Single-start fits (20 per section)", "Best log-likelihood of the 20", "R mclust default (brain datasets)"],
          XG - 14.0, Y0 + HT + 11.0, ncol=3, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.4)}, handlelength=4.0 / EM,
          columnspacing=4.0 / EM)
check_sizes(cv.fig); S.save(cv.fig, os.path.join(FIGD, "nar_figS_lottery_v11")); plt.close(cv.fig)
out["S2"] = s2

# ================================================================ S4 boundary vs interior (12 DLPFC sections), 110 mm
bd = pd.read_json(R("anisost_boundary.jsonl"), lines=True)
g = bd.groupby(["slice", "diffusion"])[["acc_boundary", "acc_interior"]].mean().unstack()
cv = Canvas(108.0, 57.5)
for k, (col, t) in enumerate([("acc_boundary", "Boundary spots"), ("acc_interior", "Interior spots")]):
    x0 = 17.0 + k * 47.0
    ax = cv.axes(x0, 7.0, 40.0, 42.0)
    for s in g.index:
        ax.plot([0, 1], [g.loc[s, (col, "linear")], g.loc[s, (col, "anisotropic")]], color=S.tint(S.FREE, 0.4), lw=0.8, zorder=1)
    ax.scatter(np.zeros(len(g)), g[(col, "linear")], color=S.FREE, s=14, lw=0, zorder=3)
    ax.scatter(np.ones(len(g)), g[(col, "anisotropic")], facecolor="white", edgecolor=S.FREE, lw=1.0, s=14, zorder=3)
    diff = g[(col, "anisotropic")] - g[(col, "linear")]
    out[col] = dict(delta=float(diff.mean()), p_exact=float(wilcoxon(diff, method="exact").pvalue), n=int(len(diff)))
    ax.set_xticks([0, 1], ["Linear\ndiffusion", "AnisoST"]); ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(0.35, 0.95); ax.set_yticks([0.4, 0.6, 0.8], ["0.4", "0.6", "0.8"] if k == 0 else [])
    ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True); ax.tick_params(**TICK)
    cv.letter(x0 - (17.0 if k == 0 else 3.5), 0, "AB"[k]); cv.title(x0 - (12.0 if k == 0 else -1.0), 0.25, t)
    if k == 0: ax.set_ylabel("Accuracy (Hungarian-matched)", labelpad=3)
out["frac_boundary"] = float(bd.groupby("slice").frac_boundary.first().mean())
lo_hi = (float(np.nanmin(g.values)), float(np.nanmax(g.values))); assert 0.35 < lo_hi[0] and lo_hi[1] < 0.95, lo_hi
check_sizes(cv.fig); S.save(cv.fig, os.path.join(FIGD, "nar_figS_boundary_v11"), max_width_mm=110.0); plt.close(cv.fig)

v8 = json.load(open(R("v8_figS_numbers.json")))
for col in ("acc_boundary", "acc_interior"):
    for k in ("delta", "p_exact", "n"):
        assert np.isclose(out[col][k], v8[col][k], atol=1e-12), (col, k)
assert np.isclose(out["frac_boundary"], v8["frac_boundary"], atol=1e-12)
v9 = json.load(open(R("v9_figS_numbers.json")))                 # V10: every number of V9 is unchanged
def same(a, b):
    if isinstance(a, dict): return isinstance(b, dict) and set(a) == set(b) and all(same(a[k], b[k]) for k in a)
    if a is None or b is None: return a is b
    return bool(np.isclose(a, b, rtol=0, atol=1e-12))
for k in ("S1", "S2", "acc_boundary", "acc_interior", "frac_boundary"):
    assert same(out[k], v9[k]), k
print({k: out[k] for k in ("acc_boundary", "acc_interior", "frac_boundary")})
print("S1 HiSTaR by row:", {k: round(v["histar"], 3) for k, v in out["S1"].items()})
