"""Manuscript V11 main Figure 3, "Sources of variation in spatial domain benchmarks" (one-week plan, N1 to N4).

  A  shares of the within-section variation: noise model (crossed design; Gaussian mixture) and protocol model (re-clustering)
  B  pairs of methods whose order swaps between two repeats that differ in one thing only (crossed set)
  C  rank agreement (Kendall tau) between two fits against the number of starts per fit, with the training-seed reference
  D  marker-gene overlap (Jaccard of the top 50) between two R mclust seeds of one embedding, by the ARI difference of the two fits
Inputs: results/v11_variation/summary.json, results/v11_markers/pairs.csv. Output: docs/figures/nar_fig_variation_v11.{pdf,png}
    python scripts/make_fig_variation_v11.py
"""
import json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE]
import figstyle_v11 as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

S.setup()
MM = S.MM
O = json.load(open(os.path.join(ROOT, "results", "v11_variation", "summary.json")))
PAIRS = os.path.join(ROOT, "results", "v11_markers", "pairs.csv")
# component colours (validated: lightness band, chroma, CVD and normal-vision separation of adjacent fills); residual is grey context
COL = dict(method="#257DE0", method_section="#00B894", seed="#F2A600", start="#6A4CE2", protocol="#F47230", residual="#BDBDBD")
NAMEC = dict(method="Method", method_section="Method × section", seed="Training seed", start="Clustering start",
             protocol="Clustering and scaling", residual="Residual")
W, H = S.WIDTH_MM, 87.0
fig = S.figure(H)


def ax_mm(x, y, w, h):
    """axes with its top-left corner at (x, y) mm from the figure's top-left corner."""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def title(x, y, s):
    fig.text(x / W, 1 - y / H, s, fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top")


# ------------------------------------------------------------------ A
title(5.0, 0.9, "Shares of the within-section variation")
S.letter(fig, 1.0, 0.9, "A")
A, B = O["model_a"]["gmm"], O["model_b"]
rows = [("Noise model", "All 9 methods", A["all"], ["method", "method_section", "seed", "start"]),
        ("Noise model", "4 learned methods", A["learned"], ["method", "method_section", "seed", "start"]),
        ("Protocol model", "All 14 methods", B["all"], ["method", "method_section", "protocol", "residual"]),
        ("Protocol model", "4 learned methods", B["learned"], ["method", "method_section", "protocol", "residual"])]
axA = ax_mm(31.0, 11.0, 51.0, 25.0)
ys = [0, 1, 2.6, 3.6]
for y, (grp, lab, d, comps) in zip(ys, rows):
    left = 0.0
    for c in comps:
        v = 100 * d["share"][c]
        axA.barh(y, v, left=left, height=0.72, color=COL[c], edgecolor="white", linewidth=0.6)
        if v >= 9:
            axA.text(left + v / 2, y, f"{v:.0f}", ha="center", va="center", fontsize=S.PT_LABEL, color=S.text_on(COL[c]))
        left += v
    if "ci" in d:                                            # 95% interval of the protocol share (bootstrap over the seven groups)
        p0 = 100 * (d["share"]["method"] + d["share"]["method_section"]); lo, hi = (100 * x for x in d["ci"]["protocol"])
        axA.plot([p0 + lo, p0 + hi], [y + 0.47, y + 0.47], color=S.INK, lw=0.75, solid_capstyle="butt", clip_on=False)
if "per_section" in A["all"]:                               # per-section noise model: method share (includes method x section)
    ps = [100 * v["method"] for v in A["all"]["per_section"].values()]
    axA.scatter(ps, [ys[0] - 0.5] * len(ps), s=7, facecolor="white", edgecolor=S.INK, linewidth=0.5, zorder=5, clip_on=False)
axA.set_ylim(4.4, -1.2); axA.set_xlim(0, 100)
axA.set_yticks(ys); axA.set_yticklabels([r[1] for r in rows])
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xticks([0, 25, 50, 75, 100]); axA.set_xlabel("Share of the variation (%)", labelpad=1.5)
for yy, g in ((-1.0, "Noise model"), (1.98, "Protocol model")):
    axA.text(-31.0 / 51.0 * 100 + 4.0 / 51.0 * 100, yy, g, ha="left", va="center", fontsize=S.PT_LABEL, fontweight="bold", clip_on=False)
hs = [Patch(facecolor=COL[c], edgecolor="none") for c in COL] + [
    Line2D([], [], ls="none", marker="o", ms=2.9, mfc="white", mec=S.INK, mew=0.5), Line2D([], [], color=S.INK, lw=0.75)]
lab = [NAMEC[c] for c in COL] + ["Method share per section", "95% interval"]
order = [0, 2, 1, 3, 4, 6, 5, 7]                            # fig.legend fills columns first; 4 columns x 2 rows
fig.legend([hs[i] for i in order], [lab[i] for i in order], loc="upper left", bbox_to_anchor=(4.0 / W, 1 - 45.0 / H), ncol=4, borderaxespad=0,
           handlelength=2.5 * MM * 72 / S.PT_LABEL, handleheight=2.5 * MM * 72 / S.PT_LABEL, handletextpad=1.5 * MM * 72 / S.PT_LABEL,
           columnspacing=1.2, frameon=False)

# ------------------------------------------------------------------ B
X0 = 90.0
title(X0, 0.9, "Pairs that swap order")
S.letter(fig, X0 - 4.0, 0.9, "B")
N = O["n2"]["crossed"]
src = [("single_starts", "Single starts"), ("best_of_20", "Best of 20 starts"), ("r_seeds", "R mclust seeds"),
       ("training_seeds", "Training seeds"), ("scaling", "Unchanged or z-scored"), ("other_clusterer", "Another clusterer")]
axB = ax_mm(X0 + 29.0, 11.0, 49.0, 25.0)
for i, (k, lab) in enumerate(src):
    a, c = 100 * N[k]["all"], 100 * N[k]["close"]
    axB.plot([a, c], [i, i], color=S.GRID, lw=1.0, zorder=1)
    axB.scatter([a], [i], s=22, facecolor="white", edgecolor=S.INK, linewidth=0.75, zorder=3)
    axB.scatter([c], [i], s=22, facecolor=S.INK, edgecolor=S.INK, linewidth=0.75, zorder=4)
ref = 100 * N["training_seeds"]["close"]
axB.axvline(ref, color=S.INK2, lw=0.5, ls=(0, (3, 2)), zorder=0)
axB.set_yticks(range(len(src))); axB.set_yticklabels([s[1] for s in src]); axB.set_ylim(len(src) - 0.4, -0.6)
axB.tick_params(axis="y", length=0); axB.spines["left"].set_visible(False)
axB.set_xlim(0, 50); axB.set_xticks([0, 10, 20, 30, 40, 50]); axB.set_xlabel("Pairs whose order swaps (%)", labelpad=1.5)
axB.grid(axis="x"); axB.set_axisbelow(True)
hb = [Line2D([], [], ls="none", marker="o", ms=4.2, mfc="white", mec=S.INK, mew=0.75),
      Line2D([], [], ls="none", marker="o", ms=4.2, mfc=S.INK, mec=S.INK, mew=0.75),
      Line2D([], [], color=S.INK2, lw=0.5, ls=(0, (3, 2)))]
fig.legend(hb, ["All pairs", "Gap below 0.05", "Training seeds"], loc="upper left", bbox_to_anchor=((X0 + 4.0) / W, 1 - 5.6 / H), ncol=3,
           borderaxespad=0, handlelength=1.6, handletextpad=0.4, columnspacing=1.0, frameon=False)

# ------------------------------------------------------------------ C
Y2 = 56.0
title(5.0, Y2, "Rank agreement against the number of starts")
S.letter(fig, 1.0, Y2, "C")
T = O["n3"]; ns = [int(n) for n in T["by_n"]]
axC = ax_mm(14.0, Y2 + 6.0, 62.0, 16.5)
axC.fill_between(ns, [T["by_n"][str(n)]["band"][0] for n in ns], [T["by_n"][str(n)]["band"][3] for n in ns], color="#D9D9D9", lw=0, zorder=1)
axC.plot(ns, [T["by_n"][str(n)]["kendall"] for n in ns], color=S.INK, lw=1.0, marker="o", ms=3.0, zorder=3)
r = T["training_seeds"]["kendall"]
axC.axhline(r, color=S.INK2, lw=0.5, ls=(0, (3, 2)), zorder=2)
axC.text(1.02, r, "Two training\nseeds", ha="left", va="center", fontsize=S.PT_LABEL, transform=axC.get_yaxis_transform(), clip_on=False)
axC.set_xscale("log"); axC.set_xticks(ns); axC.set_xticklabels([str(n) for n in ns]); axC.minorticks_off()
axC.set_xlim(0.85, 58); axC.set_ylim(0, 1); axC.set_yticks([0, 0.5, 1]); axC.set_yticklabels(["0", "0.5", "1"])
axC.set_xlabel("Starts per fit (best likelihood kept)", labelpad=1.5); axC.set_ylabel("Kendall τ", labelpad=1.5)
axC.grid(axis="y"); axC.set_axisbelow(True)

# ------------------------------------------------------------------ D
title(X0, Y2, "Marker genes after two R mclust seeds")
S.letter(fig, X0 - 4.0, Y2, "D")
axD = ax_mm(X0 + 14.0, Y2 + 6.0, 64.0, 16.5)
bins = ["<0.05", "0.05-0.1", ">0.1"]; blab = ["Below 0.05", "0.05 to 0.1", "Above 0.1"]
if os.path.exists(PAIRS):
    P = pd.read_csv(PAIRS)
    P["bin"] = ["<0.05" if x < 0.05 else ("0.05-0.1" if x <= 0.1 else ">0.1") for x in P.ari_diff]
    rng = np.random.default_rng(0)
    for i, b in enumerate(bins):
        v = P.loc[P.bin == b, "jaccard"].to_numpy()
        if len(v) == 0:
            continue
        axD.scatter(i + rng.uniform(-0.28, 0.28, len(v)), v, s=1.6, color="#9E9E9E", alpha=0.7, linewidth=0, zorder=2, rasterized=True)
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        axD.add_patch(plt.Rectangle((i - 0.33, q1), 0.66, q3 - q1, fill=False, ec=S.INK, lw=0.75, zorder=3))
        axD.plot([i - 0.33, i + 0.33], [med, med], color=S.INK, lw=1.5, solid_capstyle="butt", zorder=4)
        axD.text(i, 0.07, f"n = {len(v)}", ha="center", va="center", fontsize=S.PT_LABEL)
axD.set_xlim(-0.55, 2.55); axD.set_xticks(range(3)); axD.set_xticklabels(blab)
axD.set_ylim(0, 1.04); axD.set_yticks([0, 0.5, 1]); axD.set_yticklabels(["0", "0.5", "1"])
axD.set_xlabel("ARI difference between the two fits", labelpad=1.5); axD.set_ylabel("Jaccard", labelpad=1.5)
axD.grid(axis="y"); axD.set_axisbelow(True)

S.save(fig, os.path.join(ROOT, "docs", "figures", "nar_fig_variation_v11"))
