"""Figure 2 of manuscript V8 (variance of the clustering step), redrawn per the 5 Dec to-do PDF (R4-2 to R4-6, F4-1 to F4-5):
OrRd 0-0.5 for the ranges, PuOr for the correlation, horizontal headers with n, 'All' column after a gap in bold, STARmap in B as
'n.a.' (fewer than 2000 cells; the All column of B then averages the embeddings with more than 2000 observations, as the text),
C with two decimals, a mark at 0.03 on the range colour bar, highlight boxes on the cells the text names, family bar at the left.
Same inputs as make_figures_nar.py:fig_robustness. Also writes results/v8_fig2_numbers.json (SD over starts, mean two-start difference).
python scripts/make_fig_robust_v8.py"""
import json, os, sys
import numpy as np, pandas as pd
from itertools import combinations
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
from matplotlib.patches import Rectangle
import make_figures_nar as F           # data helpers only (load_mclust_seed, ranges)
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)
DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}
NS = {"dlpfc": 12, "starmap": 3, "merfish": 5, "brca": 1, "stereo": 3}
L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
rows, sds, two = [], [], []
for r in L:
    a = np.array([f["ARI"] for f in r["fits"]]); ll = np.array([f["ll"] for f in r["fits"]])
    rows.append(dict(dataset=r.get("dataset", "dlpfc"), method=r["method"], slice=str(r["slice"]), rng=a.max() - a.min(),
                     rho=spearmanr(ll, a).statistic))
    sds.append(a.std(ddof=1)); two.append(np.mean([abs(x - y) for x, y in combinations(a, 2)]))
LT = pd.DataFrame(rows)
MS = F.load_mclust_seed(); SR = F.ranges(MS, "seed", 2)
order = LT.groupby("method").rng.mean().sort_values(ascending=False).index.tolist(); n = len(order)
COLS = DS + ["all"]; X = [0, 1, 2, 3, 4, 5.3]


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
fig = plt.figure(figsize=(S.WIDTH, 11.6 * S.CM))
x0s = [0.155, 0.43, 0.705]; wp = 0.258; yb, hp = 0.215, 0.60
axs = [fig.add_axes([x, yb, wp, hp]) for x in x0s]
specs = [(A, S.VAR, 0.0, 0.5, "{:.2f}", "20 single-start fits"), (B, S.VAR, 0.0, 0.5, "{:.2f}", "R mclust, 10 seeds"),
         (C, S.SIGNED, -1.0, 1.0, "{:.2f}", "Likelihood vs ARI")]
for k, (ax, (Mx, cmap, vmin, vmax, fmt, title)) in enumerate(zip(axs, specs)):
    for i in range(n):
        for j, x in enumerate(X):
            v = Mx[i, j]
            if np.isnan(v):
                ax.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=S.NA, lw=0))
                ax.text(x, i, "n.a.", ha="center", va="center", fontsize=7, color=S.INK2)
            else:
                rgba = cmap((v - vmin) / (vmax - vmin)); ax.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=rgba, lw=0))
                lab = fmt.format(v).replace("-", "−")
                if k == 2 and abs(v) < 0.005: lab = "0.00"
                ax.text(x, i, lab, ha="center", va="center", fontsize=7, color=S.text_on(rgba), fontweight="bold" if j == len(X) - 1 else "normal")
            ax.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, fill=False, ec="white", lw=0.6))
    ax.set_xlim(-0.5, X[-1] + 0.5); ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(X, [f"{DSN[c]} ({NS[c]})" for c in DS] + ["All"], fontsize=7, rotation=45, ha="left", rotation_mode="anchor"); ax.xaxis.tick_top(); ax.tick_params(length=0, pad=2)
    ax.set_yticks(range(n), [S.LAB[m] for m in order] if k == 0 else []); ax.tick_params(axis="y", labelsize=8, pad=10)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.set_title(title, fontsize=9, pad=50)
    S.letter(fig, x0s[k] - (0.15 if k == 0 else 0.02), 0.995, "ABC"[k])
for i, m in enumerate(order):
    axs[0].add_patch(Rectangle((-0.5 - 0.3, i - 0.5), 0.16, 1, color=S.FAMILY[m], lw=0, clip_on=False))
# STARmap n.a. note in B
axs[1].text(1, n - 0.5 + 0.55, "fewer than\n2000 cells", ha="center", va="top", fontsize=7, color=S.INK2)
# highlights named in the text
iH = order.index("histar"); S.box(axs[0], 0.5, iH - 0.5, 1, 1)
iL = order.index("linear_diffusion"); S.box(axs[1], -0.5, iL - 0.5, 1, 1); S.box(axs[1], 1.5, iL - 0.5, 1, 1)
S.box(axs[2], -0.5, -0.5, 2, n)
axs[2].text(0.5, n - 0.5 + 0.55, "cortex", ha="center", va="top", fontsize=7, color=S.HIGHLIGHT)
# colour bars
cax1 = fig.add_axes([x0s[0] + 0.03, 0.075, x0s[1] + wp - x0s[0] - 0.06, 0.02])
cb1 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.VAR, norm=plt.Normalize(0, 0.5)), cax=cax1, orientation="horizontal", ticks=[0, 0.1, 0.2, 0.3, 0.4, 0.5])
cb1.outline.set_linewidth(0.3); cb1.ax.tick_params(labelsize=7, length=2); cb1.set_label("ARI range (max − min), A and B", fontsize=8, labelpad=1)
cb1.ax.plot([0.03, 0.03], [0, 1], color=S.HIGHLIGHT, lw=1.0)
cb1.ax.annotate("typical gap between methods (0.03)", xy=(0.03, 1.0), xytext=(0.045, 1.6), fontsize=7, color=S.HIGHLIGHT, ha="left", va="bottom",
                xycoords=("data", "axes fraction"), textcoords=("data", "axes fraction"), arrowprops=dict(arrowstyle="-", lw=0.6, color=S.HIGHLIGHT))
cax2 = fig.add_axes([x0s[2] + 0.03, 0.075, wp - 0.06, 0.02])
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap=S.SIGNED, norm=plt.Normalize(-1, 1)), cax=cax2, orientation="horizontal", ticks=[-1, -0.5, 0, 0.5, 1])
cb2.ax.set_xticklabels(["−1", "−0.5", "0", "0.5", "1"]); cb2.outline.set_linewidth(0.3); cb2.ax.tick_params(labelsize=7, length=2)
cb2.set_label("Spearman ρ, C", fontsize=8, labelpad=1)
fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig2_robust_v8.pdf")); fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig2_robust_v8.png"))
out = dict(n_embeddings=len(L), sd_mean=float(np.mean(sds)), two_start_mean=float(np.mean(two)),
           hist_starmap_A=float(A[iH, 1]), ld_dlpfc_B=float(B[iL, 0]), ld_merfish_B=float(B[iL, 2]),
           merfish_C_neg=int(np.sum(C[:, 2] < 0)), merfish_C_n=int(np.sum(~np.isnan(C[:, 2]))), B_all_note="STARmap excluded")
json.dump(out, open(R("v8_fig2_numbers.json"), "w"), indent=1); print(out)
