"""Figure 4 of manuscript V8 (accuracy with matched clustering), redrawn per the 5 Dec to-do PDF (R2-1 to R2-8, F2 items):
(A) mean ARI on the shared accuracy scale (YlGnBu 0-1), value in each cell, 1 pt box on the best value per column, 'Brain' and 'Other'
summary columns, n.a. cells in light grey; (B) half-eye plots of the 5000 hierarchical-bootstrap draws of linear diffusion minus each
method (density in the family colour at 40% opacity, median dot, 95% interval bar: dark when above zero, light when unresolved;
BayesSpace drawn as unresolved), reference row boxed; (C) rank-probability heat map (share of resamples with each rank).
Draws from results/v8_boot_draws.npz (scripts/v8_boot_draws.py; identical intervals to results/stats_cluster_aware.json).
Writes docs/figures/nar_fig4_accuracy_v8.pdf/.png.
python scripts/make_fig_accuracy_v8.py"""
import json, os, sys
import numpy as np
from scipy.stats import gaussian_kde
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)
cs = json.load(open(R("stats_cluster_aware.json"))); comp = {k.split("/", 1)[1]: v for k, v in cs["comparisons"].items() if k.startswith("robust/")}
mean_m = cs["means_robust"]
Z = np.load(R("v8_boot_draws.npz")); rank_names = list(Z["rank_names"]); ranks = Z["ranks"]
DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}
NS = {"dlpfc": 12, "starmap": 3, "merfish": 5, "brca": 1, "stereo": 3}
RK = {"linear_diffusion": "Linear diffusion", "banksy_l0.8": "BANKSY λ=0.8", "banksy_l0.2": "BANKSY λ=0.2"}
ms = [m for m in S.LAB if m in mean_m and len(mean_m[m]) == len(DS)]
ms.sort(key=lambda m: -np.mean([mean_m[m][d] for d in DS])); ms.append("bayesspace")
n = len(ms)
runs = {}
for l in open(R("benchmark_runs.jsonl")):
    r_ = json.loads(l); runs[r_["id"]] = r_
OOM = {r_["method"] for r_ in runs.values() if r_.get("status") != "ok" and "out of memory" in str(r_.get("error", ""))}

fig = plt.figure(figsize=(S.WIDTH, 12.2 * S.CM))
yb, hp = 0.255, 0.56
axA = fig.add_axes([0.15, yb, 0.345, hp]); axB = fig.add_axes([0.515, yb, 0.21, hp]); axC = fig.add_axes([0.745, yb, 0.24, hp])
# ---- A
cols = DS + ["brain", "other"]; X = [0, 1, 2, 3, 4, 5.3, 6.3]
VAL = np.full((n, len(cols)), np.nan)
for i, m in enumerate(ms):
    for j, d in enumerate(DS):
        VAL[i, j] = mean_m[m].get(d, np.nan)
    br = [mean_m[m].get(d) for d in DS[:3]]; ot = [mean_m[m].get(d) for d in DS[3:]]
    VAL[i, 5] = np.mean(br) if all(v is not None for v in br) else np.nan
    VAL[i, 6] = np.mean(ot) if all(v is not None for v in ot) else np.nan
best = np.nanargmax(VAL, axis=0)
for i, m in enumerate(ms):
    for j, x in enumerate(X):
        v = VAL[i, j]
        if np.isnan(v):
            axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=S.NA, lw=0)); axA.text(x, i, "n.a.", ha="center", va="center", fontsize=7, color=S.INK2)
        else:
            rgba = S.ACC(v); axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=rgba, lw=0))
            star = "*" if (cols[j] == "stereo" and m in OOM) else ""
            axA.text(x, i, f"{v:.2f}{star}", ha="center", va="center", fontsize=7, color=S.text_on(rgba), fontweight="bold" if j >= 5 else "normal")
        axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, fill=False, ec="white", lw=0.6))
for j, x in enumerate(X):
    axA.add_patch(Rectangle((x - 0.46, best[j] - 0.46), 0.92, 0.92, fill=False, ec=S.HIGHLIGHT, lw=1.0, zorder=5))
axA.set_xlim(-0.5, X[-1] + 0.5); axA.set_ylim(n - 0.5, -0.5)
axA.set_xticks(X, [f"{DSN[d]} ({NS[d]})" for d in DS] + ["Brain", "Other"], rotation=45, ha="left", rotation_mode="anchor")
axA.xaxis.tick_top(); axA.tick_params(length=0, pad=2)
axA.set_yticks(range(n), [S.LAB[m] for m in ms]); axA.tick_params(axis="y", labelsize=8, pad=10)
for sp in axA.spines.values(): sp.set_visible(False)
for i, m in enumerate(ms):
    axA.add_patch(Rectangle((-0.5 - 0.3, i - 0.5), 0.16, 1, color=S.FAMILY[m], lw=0, clip_on=False))
axA.plot([4.65, 4.65], [-0.5, n - 0.5], color="white", lw=0)  # gap
axA.set_title("Mean ARI", fontsize=9, pad=52)
cax = fig.add_axes([0.19, 0.125, 0.27, 0.018])
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=S.ACC, norm=plt.Normalize(0, 1)), cax=cax, orientation="horizontal", ticks=[0, 0.25, 0.5, 0.75, 1])
cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=7, length=2); cb.set_label("Mean ARI", fontsize=8, labelpad=1)
# ---- B half-eye
axB.axvspan(-0.03, 0.03, color=S.NA, lw=0, zorder=0); axB.axvline(0, color=S.INK, lw=0.5, zorder=1)
xs = np.linspace(-0.25, 0.55, 600)
for i, m in enumerate(ms):
    if m == "linear_diffusion":
        S.box(axB, -0.12, i - 0.42, 0.24, 0.84); axB.text(0, i, "reference", ha="center", va="center", fontsize=7, color=S.HIGHLIGHT); continue
    d = Z["d__robust__" + m]; c = comp[m]; col = S.FAMILY[m]
    kde = gaussian_kde(d); y = kde(xs); y = y / y.max() * 0.78
    axB.fill_between(xs, i + 0.38 - y, i + 0.38, color=col, alpha=0.4, lw=0, zorder=2)
    lo, hi = c["ci95"]; above = lo > 0 and m != "bayesspace"
    axB.plot([lo, hi], [i + 0.38, i + 0.38], color=S.INK if above else "#A0A0A0", lw=2.0, solid_capstyle="butt", zorder=3)
    axB.plot(np.median(d), i + 0.38, "o", ms=3.4, mfc="white", mec=S.INK if above else "#A0A0A0", mew=1.0, zorder=4)
axB.set_ylim(n - 0.5, -0.5); axB.set_yticks([]); axB.spines["left"].set_visible(False)
axB.set_xlim(-0.12, 0.45); axB.set_xticks([-0.1, 0, 0.1, 0.2, 0.3, 0.4], ["−0.1", "0", "0.1", "0.2", "0.3", "0.4"])
axB.grid(axis="x", color=S.GRID, lw=0.25); axB.set_axisbelow(True)
axB.set_xlabel("Linear diffusion − method (ARI)", labelpad=2)
axB.set_title("Difference", fontsize=9, pad=52)
# ---- C rank probabilities
NR = ranks.shape[1]; GRN = LinearSegmentedColormap.from_list("grn", ["#FFFFFF", "#C7E9C0", "#74C476", "#238B45", "#00441B"])
for i, m in enumerate(ms):
    key = RK.get(m, S.LAB[m])
    if key not in rank_names:
        axC.add_patch(Rectangle((0.5, i - 0.5), NR, 1, color=S.NA, lw=0)); axC.text(NR / 2 + 0.5, i, "n.a. (Visium only, not ranked)", ha="center", va="center", fontsize=7, color=S.INK2)
        continue
    j = rank_names.index(key); p = np.bincount(ranks[:, j], minlength=NR + 1)[1:] / ranks.shape[0]
    for r_, pv in enumerate(p, start=1):
        axC.add_patch(Rectangle((r_ - 0.5, i - 0.5), 1, 1, color=GRN(min(pv, 0.6) / 0.6), lw=0))
for r_ in range(1, NR + 2):
    axC.plot([r_ - 0.5] * 2, [-0.5, n - 0.5], color="white", lw=0.3)
for i in range(n + 1):
    axC.plot([0.5, NR + 0.5], [i - 0.5] * 2, color="white", lw=0.3)
axC.set_xlim(0.5, NR + 0.5); axC.set_ylim(n - 0.5, -0.5); axC.set_yticks([])
axC.set_xticks([1, 4, 8, 12, 16]); axC.set_xlabel("Rank (1 = best)", labelpad=2)
for sp in ("left",): axC.spines[sp].set_visible(False)
axC.set_title("Rank", fontsize=9, pad=52)
cax2 = fig.add_axes([0.765, 0.125, 0.2, 0.018])
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap=GRN, norm=plt.Normalize(0, 0.6)), cax=cax2, orientation="horizontal", ticks=[0, 0.2, 0.4, 0.6])
cb2.ax.set_xticklabels(["0", "0.2", "0.4", "≥0.6"]); cb2.outline.set_linewidth(0.3); cb2.ax.tick_params(labelsize=7, length=2)
cb2.set_label("Share of resamples", fontsize=8, labelpad=1)
# keys under B
fig.legend(handles=[Line2D([], [], color=S.INK, lw=2.0, label="95% interval above zero"), Line2D([], [], color="#A0A0A0", lw=2.0, label="unresolved"),
                    Patch(color=S.NA, label="±0.03 margin")],
           loc="lower left", bbox_to_anchor=(0.5, 0.055), frameon=False, fontsize=7, handlelength=1.4, labelspacing=0.25)
fig.legend(handles=[Patch(color=c, label=S.FNAME[c]) for c in (S.FREE, S.DEEP, S.STAT)], loc="lower left", bbox_to_anchor=(0.005, -0.005),
           ncol=3, frameon=False, fontsize=7, handlelength=0.8, handleheight=0.8, columnspacing=1.0)
for s, x in (("A", 0.005), ("B", 0.505), ("C", 0.735)):
    S.letter(fig, x, 0.995, s)
fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig4_accuracy_v8.pdf")); fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig4_accuracy_v8.png"))
print("written; best per column:", {c: ms[b] for c, b in zip(cols, best)}, "OOM:", OOM)
