"""Figure 3 of manuscript V8 (clustering protocol), redrawn per the 5 Dec to-do PDF (R5-1 to R5-5, N5-1 to N5-3):
(A) heat map of the change in mean ARI (matched minus default clustering) per dataset and the group-level change (All), PuOr scale;
(B) group-level change per method with its 95% hierarchical-bootstrap interval as horizontal bars (purple higher, brown lower),
asterisk if the Holm-adjusted Wilcoxon P over sections < 0.05 (none);
(C) share of the 24 sections in which matched clustering was higher (purple), lower (brown) or equal (grey).
Same numbers as Supplementary Tables S11 and S12 (scripts/v7_numbers.py). Rows sorted by the group-level change; family bar at the left;
SEDR and NichePCA (largest drop and gain) boxed. Writes docs/figures/nar_fig3_protocol_v8.pdf/.png and results/v8_fig3_numbers.json.
python scripts/make_fig_protocol_v8.py"""
import json, os, sys
import numpy as np
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
from matplotlib.patches import Rectangle
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)
src = open(os.path.join(HERE, "stats_cluster_aware.py")).read()
ns = {"__file__": os.path.join(HERE, "stats_cluster_aware.py"), "__name__": "stats_v8f3"}
os.environ.pop("STATS_EXCLUDE", None); os.environ.pop("STATS_SOURCE", None)
exec(compile(src[:src.index("test_sec = SEC[")], "stats_cluster_aware.py", "exec"), ns)
series, ROB, STD = ns["series"], ns["ROB"], ns["STD"]
mm = json.load(open(R("v3_paired_effects.json")))["matched_minus_default"]
DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}
NS = {"dlpfc": 12, "starmap": 3, "merfish": 5, "brca": 1, "stereo": 3}


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); n = len(p); adj = np.empty(n); run = 0.0
    for k, i in enumerate(o):
        run = max(run, min(1.0, (n - k) * p[i])); adj[i] = run
    return adj


rows = []
for m in mm:
    a_, b_ = series(STD[m] if m != "linear_diffusion" else "linear_diffusion_single_gmm"), series(ROB[m])
    d = {k: b_[k] - a_[k] for k in a_ if k in b_}
    v = np.array(list(d.values()))
    per = {ds: float(np.mean([x for (dd, _), x in d.items() if dd == ds])) for ds in DS if any(dd == ds for dd, _ in d)}
    rows.append(dict(m=m, per=per, gw=mm[m]["group_weighted"], up=int((v > 0).sum()), down=int((v < 0).sum()), n=len(v),
                     p=float(wilcoxon(v).pvalue) if np.any(v != 0) else 1.0))
for r, a in zip(rows, holm([r["p"] for r in rows])):
    r["p_holm"] = float(a)
rows.sort(key=lambda r: -r["gw"]["d"])
n = len(rows)
fig = plt.figure(figsize=(S.WIDTH, 10.4 * S.CM))
axA = fig.add_axes([0.17, 0.245, 0.45, 0.62]); axB = fig.add_axes([0.645, 0.245, 0.215, 0.62]); axC = fig.add_axes([0.88, 0.245, 0.105, 0.62])
# A: heat map
cols = DS + ["all"]; X = [0, 1, 2, 3, 4, 5.35]
LIM = 0.4
for i, r in enumerate(rows):
    for x, c in zip(X, cols):
        v = r["gw"]["d"] if c == "all" else r["per"].get(c, np.nan)
        rgba = S.SIGNED((v + LIM) / (2 * LIM))
        axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, color=rgba, lw=0))
        axA.add_patch(Rectangle((x - 0.5, i - 0.5), 1, 1, fill=False, ec="white", lw=0.6))
        lab = f"{v:+.2f}".replace("-", "−")
        if abs(v) < 0.005: lab = "0.00"
        axA.text(x, i, lab, ha="center", va="center", fontsize=7, color=S.text_on(rgba), fontweight="bold" if c == "all" else "normal")
axA.set_xlim(-0.5, X[-1] + 0.5); axA.set_ylim(n - 0.5, -0.5)
axA.set_xticks(X, [f"{DSN[c]}\nn = {NS[c]}" for c in DS] + ["All\n7 groups"]); axA.xaxis.tick_top(); axA.tick_params(length=0, pad=2)
axA.set_yticks(range(n), [S.LAB[r["m"]] for r in rows]); axA.tick_params(axis="y", labelsize=8, pad=12)
for sp in axA.spines.values(): sp.set_visible(False)
for i, r in enumerate(rows):
    axA.add_patch(Rectangle((-0.5 - 0.27, i - 0.5), 0.14, 1, color=S.FAMILY[r["m"]], lw=0, clip_on=False))
# B: group-level change with interval
axB.axvline(0, color=S.INK, lw=0.5, zorder=1)
for i, r in enumerate(rows):
    g = r["gw"]; col = S.UP if g["d"] > 0 else S.DOWN
    axB.barh(i, g["d"], height=0.62, color=col, lw=0, zorder=2)
    axB.plot([g["lo"], g["hi"]], [i, i], color=S.INK, lw=0.8, zorder=3)
    for e in (g["lo"], g["hi"]):
        axB.plot([e, e], [i - 0.15, i + 0.15], color=S.INK, lw=0.8, zorder=3)
    if r["p_holm"] < 0.05:
        axB.text(g["hi"] + 0.01, i, "*", ha="left", va="center", fontsize=8)
axB.set_ylim(n - 0.5, -0.5); axB.set_yticks([]); axB.spines["left"].set_visible(False)
lo_min = min(r["gw"]["lo"] for r in rows); hi_max = max(r["gw"]["hi"] for r in rows)
axB.set_xlim(min(-0.25, lo_min - 0.02), max(0.2, hi_max + 0.02))
axB.set_xticks([-0.2, -0.1, 0, 0.1, 0.2], ["\u22120.2", "", "0", "", "0.2"])
axB.grid(axis="x", color=S.GRID, lw=0.25); axB.set_axisbelow(True)
axB.set_xlabel("Change in mean ARI\n(95% interval)", labelpad=2)
# C: share of sections higher / lower
for i, r in enumerate(rows):
    u, d_ = r["up"] / r["n"], r["down"] / r["n"]
    axC.barh(i, u, height=0.62, color=S.UP, lw=0); axC.barh(i, 1 - u - d_, left=u, height=0.62, color=S.NA, lw=0)
    axC.barh(i, d_, left=1 - d_, height=0.62, color=S.DOWN, lw=0)
axC.axvline(0.5, color="white", lw=0.6, ls=(0, (2, 1.5)))
axC.set_ylim(n - 0.5, -0.5); axC.set_yticks([]); axC.spines["left"].set_visible(False); axC.set_xlim(0, 1)
axC.set_xticks([0, 0.5, 1], ["0", "50", "100"]); axC.set_xlabel("Higher (%)\nof 24", labelpad=2)
# titles, keys, highlights
axA.set_title("Matched minus default clustering, mean ARI", fontsize=9, pad=24)
axB.set_title("All groups", fontsize=9, pad=24); axC.set_title("Sections", fontsize=9, pad=24)
for name, lab in (("nichepca", "largest gain"), ("sedr", "largest drop")):
    i = [r["m"] for r in rows].index(name)
    S.box(axA, -0.5, i - 0.5, X[-1] + 1.0, 1.0)
cax = fig.add_axes([0.25, 0.095, 0.29, 0.018])
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=S.SIGNED, norm=plt.Normalize(-LIM, LIM)), cax=cax, orientation="horizontal", ticks=[-0.4, -0.2, 0, 0.2, 0.4])
cb.ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2", "0.4"]); cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=7, length=2)
fig.text(0.245, 0.104, "matched lower", ha="right", va="center", fontsize=7, color=S.DOWN)
fig.text(0.545, 0.104, "matched higher", ha="left", va="center", fontsize=7, color=S.UP)
from matplotlib.lines import Line2D
fig.legend(handles=[Rectangle((0, 0), 1, 1, color=c) for c in (S.FREE, S.DEEP, S.STAT)], labels=[S.FNAME[c] for c in (S.FREE, S.DEEP, S.STAT)],
           loc="lower left", bbox_to_anchor=(0.16, -0.005), ncol=3, columnspacing=1.5, frameon=False, fontsize=7, handlelength=0.8, handleheight=0.8, labelspacing=0.2)
for s, x in (("A", 0.005), ("B", 0.625), ("C", 0.865)):
    S.letter(fig, x, 0.995, s)
fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig3_protocol_v8.pdf")); fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig3_protocol_v8.png"))
json.dump({r["m"]: dict(per=r["per"], gw=r["gw"], up=r["up"], down=r["down"], n=r["n"], p_holm=r["p_holm"]) for r in rows},
          open(R("v8_fig3_numbers.json"), "w"), indent=1)
print("written nar_fig3_protocol_v8; Holm<0.05:", sum(r["p_holm"] < 0.05 for r in rows), "max |per-dataset|", max(abs(v) for r in rows for v in r["per"].values()))
