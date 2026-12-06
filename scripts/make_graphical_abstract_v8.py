"""Graphical abstract of manuscript V8 (to-do G5): 5:2 landscape, 160 x 64 mm, sans serif 12-14 pt, little text.
Left: one fixed HiSTaR embedding of DLPFC section 151669 clustered from 20 random starts (ARI of each start; results/clustering_lottery.jsonl).
Right: linear diffusion minus each of the 16 comparators under matched clustering with 95% hierarchical-bootstrap intervals
(results/stats_cluster_aware.json) and the number significant after Holm adjustment (results/v7_exact_tests.json).
python scripts/make_graphical_abstract_v8.py -> docs/figures/nar_graphical_abstract_v8.pdf|png"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)
fits = None
for l in open(R("clustering_lottery.jsonl")):
    r = json.loads(l)
    if r["method"] == "histar" and str(r["slice"]) == "151669" and r.get("dataset", "dlpfc") == "dlpfc":
        fits = np.array([f["ARI"] for f in r["fits"]])
cs = json.load(open(R("stats_cluster_aware.json"))); E = json.load(open(R("v7_exact_tests.json")))
comp = sorted([(k.split("/", 1)[1], v) for k, v in cs["comparisons"].items() if k.startswith("robust/")], key=lambda kv: kv[1]["delta"])
W, H = 16.0, 6.4
fig = plt.figure(figsize=(W * S.CM, H * S.CM))
fig.text(0.5, 0.95, "Spatial domain benchmarks: the clustering step matters", ha="center", va="top", fontsize=14, fontweight="bold")
ax = fig.add_axes([0.06, 0.22, 0.38, 0.34])
jit = np.random.default_rng(0).uniform(-0.25, 0.25, len(fits))
ax.scatter(fits, jit, s=38, color=S.DEEP, alpha=0.85, lw=0)
ax.set_xlim(0, 1); ax.set_ylim(-0.6, 0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False)
ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"]); ax.tick_params(labelsize=12); ax.set_xlabel("ARI", fontsize=12, labelpad=1)
ax.annotate("", xy=(fits.max(), 0.48), xytext=(fits.min(), 0.48), arrowprops=dict(arrowstyle="<->", lw=1.2, color=S.INK))
ax.text(fits.mean(), 0.52, f"{fits.min():.2f} to {fits.max():.2f}", ha="center", va="bottom", fontsize=12)
ax.set_title("One embedding, 20 random starts", fontsize=12, fontweight="normal", pad=22)
ax2 = fig.add_axes([0.56, 0.22, 0.40, 0.42])
ax2.axvspan(-0.03, 0.03, color=S.NA, lw=0); ax2.axvline(0, color=S.INK, lw=0.8)
for i, (m, v) in enumerate(comp):
    lo, hi = v["ci95"]; col = S.FAMILY[m]
    ax2.plot([lo, hi], [i, i], color=col, lw=1.6); ax2.plot(v["delta"], i, "o", ms=4.5, color=col)
ax2.set_yticks([]); ax2.spines["left"].set_visible(False); ax2.set_ylim(-1, len(comp))
ax2.set_xlim(-0.12, 0.42); ax2.set_xticks([0, 0.2, 0.4], ["0", "0.2", "0.4"]); ax2.tick_params(labelsize=12)
ax2.set_xlabel("Reference minus method (ARI)", fontsize=12, labelpad=1)
ax2.set_title(f"16 methods vs a training-free reference:\n{E['n_sig_holm']} of 16 significant after Holm", fontsize=12, fontweight="normal", pad=4)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(ROOT, "docs", "figures", f"nar_graphical_abstract_v8.{ext}"))
print("range", fits.min(), fits.max(), "holm", E["n_sig_holm"])
