"""Main Figure 3, "Sources of variation in spatial domain benchmarks".

  A  shares of the within-section variation: crossed design (Gaussian mixture) and re-clustering
  B  pairs of methods whose order swaps between two repeats that differ in one thing only (crossed set)
  C  rank agreement (Kendall tau) between two fits against the number of starts per fit, with the training-seed reference
  D  marker-gene overlap (Jaccard of the top 50) between two R mclust seeds of one embedding, by the ARI difference of the two fits
Inputs: results/variation/summary.json, results/markers/pairs.csv. Output: docs/figures/fig_variation.{pdf,png}
    python scripts/fig_variation.py
"""
import json, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE]
import figstyle as S  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

S.setup()
MM = S.MM
O = json.load(open(os.path.join(ROOT, "results", "variation", "summary.json")))
PAIRS = os.path.join(ROOT, "results", "markers", "pairs.csv")
# component colours: every pair was checked for colour-blind readers (smallest difference 11.8 OKLab units x 100, protanopia; target 8)
COL = dict(method="#257DE0", method_section="#00B894", seed="#F2A600", start="#8C2D78", protocol="#D55E00", residual="#D0D0D0")
NAMEC = dict(method="Method", method_section="Method × section", seed="Training seed", start="Clustering start",
             protocol="Clustering and scaling", residual="Residual")
W, H = S.WIDTH_MM, 99.0
YT = 1.0                                                     # top of the panel titles (mm from the top of the canvas)
Y2 = 68.0                                                    # top of the titles of the second row
fig = S.figure(H)


def ax_mm(x, y, w, h):
    """axes with its top-left corner at (x, y) mm from the figure's top-left corner."""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def title(x, y, s):
    fig.text(x / W, 1 - (y + 0.25) / H, s, fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top")


# ------------------------------------------------------------------ A
title(5.5, YT, "Variation within sections")
S.letter(fig, 1.0, YT, "A")
A, B = O["model_a"]["gmm"], O["model_b"]
rows = [("All 9 methods", A["all"], ["method", "method_section", "seed", "start"]),
        ("4 learned methods", A["learned"], ["method", "method_section", "seed", "start"]),
        ("All 14 methods", B["all"], ["method", "method_section", "protocol", "residual"]),
        ("4 learned methods", B["learned"], ["method", "method_section", "protocol", "residual"])]
AX, AW, AH = 33.0, 48.0, 31.0                                # panel A axes: left, width, height (mm)
axA = ax_mm(AX, 8.0, AW, AH)
ys = [0, 1, 3.0, 4.0]; Y0, Y1 = -1.45, 4.75                  # bar rows; axis limits (top, bottom)
mm_y = (Y1 - Y0) / AH                                        # axis units per mm
for y, (lab, d, comps) in zip(ys, rows):
    left = 0.0
    for c in comps:
        v = 100 * d["share"][c]
        axA.barh(y, v, left=left, height=0.72, color=COL[c], edgecolor="white", linewidth=0.6)
        if v >= 5:                                           # a digit needs 1.6 mm of the bar
            axA.text(left + v / 2, y, f"{v:.0f}", ha="center", va="center", fontsize=S.PT_LABEL, color=S.text_on(COL[c]))
        elif c == "method":                                  # too narrow: the value stands left of the bar
            axA.text(-1.0 / AW * 100, y, f"{v:.0f}", ha="right", va="center", fontsize=S.PT_LABEL, clip_on=False)
        else:
            raise RuntimeError("a narrow segment that is not the first one has no place for its value")
        left += v
    if "ci" in d:                                            # 95% interval of the protocol share (bootstrap over the seven groups)
        p0 = 100 * (d["share"]["method"] + d["share"]["method_section"]); lo, hi = (100 * x for x in d["ci"]["protocol"])
        axA.plot([p0 + lo, p0 + hi], [y + 0.50, y + 0.50], color=COL["protocol"], lw=1.25, solid_capstyle="butt", clip_on=False)
ps = [100 * v["method"] for v in A["all"]["per_section"].values()]     # fitted per section: the method share includes method x section
axA.scatter(ps, [ys[0] - 0.5 - 0.8 * mm_y] * len(ps), s=7, facecolor="white", edgecolor=S.INK, linewidth=0.5, zorder=5, clip_on=False)
axA.set_ylim(Y1, Y0); axA.set_xlim(0, 100)
axA.set_yticks(ys); axA.set_yticklabels([])
for y, r in zip(ys, rows):                                   # row labels in one column, left of the values of the narrow segments
    axA.text(-4.0 / AW * 100, y, r[0], ha="right", va="center", fontsize=S.PT_LABEL, clip_on=False)
axA.tick_params(axis="y", length=0)
axA.spines["left"].set_visible(False)
axA.set_xticks([0, 25, 50, 75, 100]); axA.set_xlabel("Share of the variation (%)", labelpad=1.5)
for yy, g in ((-1.0, "Crossed design"), (2.05, "Re-clustering")):
    axA.text((5.5 - AX) / AW * 100, yy, g, ha="left", va="center", fontsize=S.PT_LABEL, fontweight="bold", clip_on=False)
hs = [Patch(facecolor=COL[c], edgecolor="none") for c in COL] + [
    Line2D([], [], ls="none", marker="o", ms=2.9, mfc="white", mec=S.INK, mew=0.5), Line2D([], [], color=COL["protocol"], lw=1.25)]
lab = [NAMEC[c] for c in COL] + ["Method, one section alone", "95% interval"]
order = [0, 1, 2, 3, 4, 7, 5, 6]                             # two columns of four, filled column by column
fig.legend([hs[i] for i in order], [lab[i] for i in order], loc="upper left", bbox_to_anchor=(5.5 / W, 1 - 48.5 / H), ncol=2, borderaxespad=0,
           handlelength=2.5 * MM * 72 / S.PT_LABEL, handleheight=2.5 * MM * 72 / S.PT_LABEL, handletextpad=1.5 * MM * 72 / S.PT_LABEL,
           columnspacing=2.0, labelspacing=0.35, frameon=False)

# ------------------------------------------------------------------ B
X0 = 91.0
title(X0 + 4.5, YT, "Pairs that swap order")
S.letter(fig, X0, YT, "B")
N = O["n2"]["crossed"]
src = [("single_starts", "Single starts"), ("best_of_20", "Best of 20 starts"), ("r_seeds", "R mclust seeds"),
       ("training_seeds", "Training seeds"), ("scaling", "Unchanged or z-scored"), ("other_clusterer", "Another clusterer")]
src.sort(key=lambda s: N[s[0]]["all"])                       # rows from the lowest to the highest rate over all pairs
axB = ax_mm(X0 + 33.0, 8.0, 44.5, AH)
for i, (k, lab) in enumerate(src):
    a, c = 100 * N[k]["all"], 100 * N[k]["close"]
    axB.plot([a, c], [i, i], color="#BFBFBF", lw=1.0, zorder=1)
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
fig.legend(hb, ["All pairs of methods", "Close pairs (ARI gap below 0.05)", "Close pairs, two training seeds"], loc="upper left",
           bbox_to_anchor=((X0 + 26.0) / W, 1 - 48.5 / H), ncol=1, borderaxespad=0, handlelength=1.6, handletextpad=0.5,
           labelspacing=0.35, frameon=False)

# ------------------------------------------------------------------ C
title(5.5, Y2, "Rank agreement and starts")
S.letter(fig, 1.0, Y2, "C")
T = O["n3"]; ns = [int(n) for n in T["by_n"]]
axC = ax_mm(14.0, Y2 + 6.0, 59.0, 16.5)
axC.fill_between(ns, [T["by_n"][str(n)]["band"][0] for n in ns], [T["by_n"][str(n)]["band"][3] for n in ns], color="#D9D9D9", lw=0, zorder=1)
axC.plot(ns, [T["by_n"][str(n)]["kendall"] for n in ns], color=S.INK, lw=1.0, marker="o", ms=3.0, zorder=3)
r = T["training_seeds"]["kendall"]
axC.axhline(r, color=S.INK2, lw=0.5, ls=(0, (3, 2)), zorder=2)
axC.text(1.02, r, "Training\nseeds", ha="left", va="center", fontsize=S.PT_LABEL, transform=axC.get_yaxis_transform(), clip_on=False)
axC.set_xscale("log"); axC.set_xticks(ns); axC.set_xticklabels([str(n) for n in ns]); axC.minorticks_off()
axC.set_xlim(0.85, 58); axC.set_ylim(0, 1); axC.set_yticks([0, 0.5, 1]); axC.set_yticklabels(["0", "0.5", "1"])
axC.set_xlabel("Starts per fit (best likelihood kept)", labelpad=1.5); axC.set_ylabel("Kendall τ", labelpad=1.5)
axC.grid(axis="y"); axC.set_axisbelow(True)

# ------------------------------------------------------------------ D
title(X0 + 4.5, Y2, "Marker-gene overlap")
S.letter(fig, X0, Y2, "D")
axD = ax_mm(X0 + 14.0, Y2 + 6.0, 63.5, 16.5)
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
        blab[i] += f"\n(n = {len(v)})"
axD.set_xlim(-0.55, 2.55); axD.set_xticks(range(3)); axD.set_xticklabels(blab, linespacing=1.1)
axD.set_ylim(0, 1.04); axD.set_yticks([0, 0.5, 1]); axD.set_yticklabels(["0", "0.5", "1"])
axD.set_xlabel("ARI difference between the two fits", labelpad=1.5); axD.set_ylabel("Jaccard", labelpad=1.5)
axD.grid(axis="y"); axD.set_axisbelow(True)

S.save(fig, os.path.join(ROOT, "docs", "figures", "fig_variation"), exact_width=True)
