"""Figure 6 of manuscript V8 (simulation of domain size), redrawn per the 5 Dec to-do PDF (N6-1 to N6-12): V8 palette, bold panel letters,
one key row above A and B, design text moved to the caption, panel E with example simulated tissues, two-level axis in C.
Data as before: results/newdata_sim_ari_table.csv, newdata_sim_delta.csv, paper_review_numbers.json (D_reduced); tissue maps from
scripts/simulate_domains.py:domain_map (replicate 0). Writes docs/figures/nar_fig6_simulation_v8.pdf/.png.
python scripts/make_fig_simulation_v8.py"""
import csv, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
from figstyle_v8 import *          # noqa: F401,F403
import figstyle_v8 as S
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap
from simulate_domains import domain_map

S.setup()
OUT = os.path.join(ROOT, "docs", "figures")
A_P, B_P = [1, 2, 4, 7], [3, 5, 8, 12, 20]
rows = list(csv.DictReader(open(os.path.join(ROOT, "results", "newdata_sim_ari_table.csv"))))
ari = {(r["method"], r["geometry"], int(r["param"])): float(r["ari_mean"]) for r in rows if r["design"].startswith("full")}
delta = list(csv.DictReader(open(os.path.join(ROOT, "results", "newdata_sim_delta.csv"))))
red = json.load(open(os.path.join(ROOT, "results", "paper_review_numbers.json")))["D_reduced"]
ORDER = ["linear_diffusion", "anisost", "pca_gmm", "histar", "spagcn", "banksy_l0.8", "banksy_l0.2", "nichepca"]
STY = {"linear_diffusion": dict(lw=2.0, ls="-", marker="o", mfc=S.FREE),
       "anisost": dict(lw=1.0, ls=":", marker="s", mfc=S.FREE),
       "pca_gmm": dict(lw=1.0, ls="-.", marker="o", mfc="white"),
       "histar": dict(lw=1.0, ls="-", marker="s", mfc=S.DEEP),
       "spagcn": dict(lw=1.0, ls=":", marker="D", mfc="white"),
       "banksy_l0.8": dict(lw=1.0, ls="-", marker="^", mfc=S.STAT),
       "banksy_l0.2": dict(lw=1.0, ls=":", marker="^", mfc="white"),
       "nichepca": dict(lw=1.0, ls="--", marker="D", mfc=S.STAT)}
JIT = dict(zip(ORDER, np.linspace(-0.15, 0.15, len(ORDER))))

fig = plt.figure(figsize=(S.WIDTH, 13.2 * S.CM))
H = 13.2
def fy(cm): return 1 - cm / H          # figure y from cm below the top
# row 1: A, B, C
axA = fig.add_axes([0.075, fy(6.0), 0.255, fy(1.55) - fy(6.0)])
axB = fig.add_axes([0.385, fy(6.0), 0.255, fy(1.55) - fy(6.0)])
axC = fig.add_axes([0.725, fy(6.0), 0.265, fy(1.55) - fy(6.0)])
for ax, geo, ps, xl, ttl in ((axA, "A", A_P, "Band repeats, m", "Layered bands"), (axB, "B", B_P, "Block side, w (spots)", "Random blocks")):
    x = np.arange(len(ps))
    for m in ORDER:
        st = dict(STY[m]); mfc = st.pop("mfc")
        y = [ari.get((m, geo, p), np.nan) for p in ps]
        ax.plot(x + JIT[m], y, color=S.FAMILY[m], ms=3.2, mfc=mfc, mec=S.FAMILY[m], mew=0.8, label=S.LAB[m], zorder=4 if m == "linear_diffusion" else 3, **st)
    ax.set_xticks(x, [str(p) for p in ps]); ax.set_xlabel(xl, labelpad=2); ax.set_ylim(0.2, 1.0); ax.set_xlim(-0.45, len(ps) - 0.55)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0]); ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True)
    ax.set_title(ttl, fontsize=9, pad=3)
axA.set_ylabel("Mean ARI"); axB.set_yticklabels([])
axA.text(3.35, 0.25, "narrower bands →", fontsize=7, color=S.INK2, ha="right", va="center")
h, l = axA.get_legend_handles_labels()
fig.legend(h, l, loc="upper left", ncol=8, frameon=False, bbox_to_anchor=(0.035, fy(0.42)), handlelength=2.2, columnspacing=0.7,
           handletextpad=0.4, fontsize=7)
# C: linear diffusion minus PCA per setting
pos = list(range(4)) + [x + 4.8 for x in range(5)]
for p_, d in zip(pos, delta):
    v, lo, hi = float(d["delta"]), float(d["ci_low"]), float(d["ci_high"])
    col = S.UP if v > 0 else S.DOWN; filled = lo > 0 or hi < 0
    axC.plot([p_, p_], [lo, hi], color=col, lw=1.0, zorder=2)
    axC.plot(p_, v, "o", ms=4.2, mfc=col if filled else "white", mec=col, mew=1.0, zorder=3)
axC.axhline(0, color=S.INK, lw=0.5); axC.set_ylim(-0.7, 0.3); axC.set_xlim(-0.6, pos[-1] + 0.6)
axC.set_xticks(pos, [d["param"] for d in delta]); axC.tick_params(axis="x", length=2)
axC.grid(axis="y", color=S.GRID, lw=0.25); axC.set_axisbelow(True)
axC.set_ylabel("Linear diffusion − PCA (ARI)")
axC.text(1.5, -0.19, "Band repeats, m", transform=axC.get_xaxis_transform(), ha="center", va="top", fontsize=8)
axC.text(4.8 + 2, -0.19, "Block side, w", transform=axC.get_xaxis_transform(), ha="center", va="top", fontsize=8)
for x0, x1 in ((-0.3, 3.3), (4.5, 8.1)):
    axC.plot([x0, x1], [-0.155, -0.155], color=S.INK2, lw=0.5, transform=axC.get_xaxis_transform(), clip_on=False)
axC.set_title("Linear diffusion − PCA", fontsize=9, pad=3)
axC.legend(handles=[Line2D([], [], marker="o", ls="", mfc=S.UP, mec=S.UP, ms=4, label="higher"),
                    Line2D([], [], marker="o", ls="", mfc=S.DOWN, mec=S.DOWN, ms=4, label="lower"),
                    Line2D([], [], marker="o", ls="", mfc="#777777", mec="#777777", ms=4, label="interval excludes 0"),
                    Line2D([], [], marker="o", ls="", mfc="white", mec="#777777", ms=4, label="interval includes 0")],
           loc="upper left", bbox_to_anchor=(-0.55, -0.17), bbox_transform=axC.transData, frameon=False, fontsize=7, handletextpad=0.2,
           labelspacing=0.2, borderaxespad=0.0)
# row 2: D heat map and E tissues
ms = ["bass", "stagate", "graphst", "deepst", "ccst", "spatial_mgcn", "spaceflow"]
M = np.array([red[m] for m in ms], float)
axD = fig.add_axes([0.135, fy(12.75), 0.47, fy(8.85) - fy(12.75)])
im = axD.imshow(M, cmap=S.ACC, vmin=0, vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        axD.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=7, color=S.text_on(S.ACC(M[i, j])))
axD.set_xticks(range(9), [str(p) for p in A_P + B_P]); axD.xaxis.tick_top(); axD.tick_params(length=0, pad=1.5)
axD.set_yticks(range(len(ms)), [S.LAB[m] for m in ms]); axD.tick_params(axis="y", labelsize=8, pad=8)
axD.axvline(3.5, color="white", lw=2.5)
for sp in axD.spines.values(): sp.set_visible(False)
for i, m in enumerate(ms):
    axD.add_patch(plt.Rectangle((-0.5 - 0.2, i - 0.5), 0.12, 1, color=S.FAMILY[m], lw=0, clip_on=False,
                                transform=axD.transData))
axD.text(1.5, -1.25, "Band repeats, m", ha="center", va="bottom", fontsize=8)
axD.text(6.0, -1.25, "Block side, w", ha="center", va="bottom", fontsize=8)
axD.set_title("Seven slower methods, one tissue", fontsize=9, pad=33)
cax = fig.add_axes([0.62, fy(12.75), 0.012, fy(8.85) - fy(12.75)])
cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1]); cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=7, length=2)
cb.set_label("ARI", fontsize=8, labelpad=2)
# E: example tissues (replicate 0) in the layer palette
cm6 = ListedColormap(S.LAYERS[:6])
ex = [(1, 1, "Bands, m = 1"), (1, 7, "Bands, m = 7"), (2, 3, "Blocks, w = 3"), (2, 20, "Blocks, w = 20")]
x0 = 0.725; wmap = 15 * 0.1 / 17.17
for k, (g, p, t) in enumerate(ex):
    r, c = divmod(k, 2)
    ax = fig.add_axes([x0 + c * (wmap + 0.03), fy(8.85 + 0.15 + (r + 1) * 1.95) , wmap, 1.55 / H])
    ax.imshow(domain_map(g, p, 0), cmap=cm6, vmin=-0.5, vmax=5.5, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([]); [s_.set_linewidth(0.4) for s_ in ax.spines.values()]
    for s_ in ("top", "right"): ax.spines[s_].set_visible(True)
    ax.set_title(t, fontsize=7, fontweight="normal", pad=1.5)
fig.text(x0 + wmap + 0.015, fy(7.72), "Simulated tissues", ha="center", va="bottom", fontsize=9, fontweight="bold")
for s, x, y in (("A", 0.005, fy(1.05)), ("B", 0.345, fy(1.05)), ("C", 0.655, fy(1.05)), ("D", 0.005, fy(7.45)), ("E", 0.69, fy(7.45))):
    S.letter(fig, x, y, s)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OUT, f"nar_fig6_simulation_v8.{ext}"))
print("written nar_fig6_simulation_v8")
