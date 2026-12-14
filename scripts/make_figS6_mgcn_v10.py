"""Supplementary Figure S6 of manuscript V10 (Spatial-MGCN ARI after every training epoch): the V9 figure (scripts/make_figS6_mgcn_v9.py,
to-do S-4) rebuilt with figstyle_v10 at 172 mm wide (8 pt at final size, placed with no scaling). Only change from V9: the key below the
panels is centred on the figure with tighter column spacing so it stays inside 172 mm. Panels: one per dataset with letters A-D, one
line per section in a 40% tint of the deep-encoder red, the label-selected epoch (maximum over epochs, as the released test scripts
report) as a black-outlined #E64B35 dot, the final epoch used in the benchmark as an open circle.
Data: results/mgcn_epochs/*.json (rerun with seed 0 on the sections of the label-selection comparison and the breast cancer section;
Stereo-seq was not part of that rerun). Writes docs/figures/nar_figS6_mgcn_v10.pdf/.png.
python scripts/make_figS6_mgcn_v10.py"""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v10 as S
plt = S.plt
from matplotlib.lines import Line2D
S.setup()

E = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(ROOT, "results", "mgcn_epochs", "*.json")))]
G = {}
for e in E:
    G.setdefault(e["dataset"], []).append(e)
DSN = [("dlpfc", "DLPFC"), ("starmap", "STARmap"), ("merfish", "MERFISH"), ("brca", "Breast cancer")]
assert set(G) == {d for d, _ in DSN}, set(G)
for e in E:   # the plotted selected epoch is the stored one
    a = np.asarray(e["epoch_ari"])
    assert int(np.argmax(a)) == e["best_epoch"] and abs(a.max() - e["label_selected"]) < 1e-9, e["section"]

H_MM = 58.0
fig = S.figure(H_MM)
W_MM = S.WIDTH_MM
RED = S.DEEP; LINE = S.tint(RED, 0.4)
x0, gap, top, h = 14.0, 5.0, 8.0, 34.0
w = (W_MM - 3.5 - x0 - 3 * gap) / 4
allv = np.concatenate([np.asarray(e["epoch_ari"]) for e in E])
ylo, yhi = np.floor(allv.min() * 10) / 10, np.ceil(allv.max() * 10) / 10
axs = []
for k, (ds, name) in enumerate(DSN):
    xl = x0 + k * (w + gap)
    ax = fig.add_axes([xl / W_MM, 1 - (top + h) / H_MM, w / W_MM, h / H_MM]); axs.append(ax)
    g = sorted(G[ds], key=lambda e: e["section"])
    for e in g:
        a = np.asarray(e["epoch_ari"]); ax.plot(np.arange(len(a)), a, color=LINE, lw=0.8, zorder=2)
    for e in g:
        a = np.asarray(e["epoch_ari"])
        ax.plot(len(a) - 1, a[-1], "o", ms=3.6, mfc="white", mec=S.INK, mew=0.7, zorder=4, clip_on=False)
        ax.plot(int(np.argmax(a)), a.max(), "o", ms=3.8, mfc=RED, mec=S.INK, mew=0.7, zorder=5, clip_on=False)
    ax.set_xlim(-4, g[0]["n_epochs"] + 3); ax.set_ylim(ylo, yhi)
    ax.set_xticks([0, 50, 100, 150, 200]); ax.set_xlabel("Training epoch", labelpad=1.5)
    ax.yaxis.grid(True, color=S.GRID, lw=0.25); ax.set_axisbelow(True)
    if k == 0:
        ax.set_ylabel("ARI ($k$-means, fixed seed)", labelpad=2)
    else:
        ax.tick_params(axis="y", labelleft=False)
    n = len(g)
    L = 1.0 if k == 0 else xl - 3.0
    S.letter(fig, L, 1.0, "ABCD"[k])
    fig.text((L + 4.5) / W_MM, 1 - 1.25 / H_MM, f"{name} ({n})", fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top")
fig.legend([Line2D([], [], color=LINE, lw=0.8), Line2D([], [], ls="none", marker="o", ms=3.8, mfc=RED, mec=S.INK, mew=0.7),
            Line2D([], [], ls="none", marker="o", ms=3.6, mfc="white", mec=S.INK, mew=0.7)],
           ["one section", "label-selected epoch (highest ARI; released test scripts)", "final epoch (used in the benchmark)"],
           loc="upper center", bbox_to_anchor=(0.5 * (1.0 + W_MM - 1.0) / W_MM, 1 - (top + h + 9.5) / H_MM), ncol=3, fontsize=S.PT_LABEL,
           handlelength=1.8, handletextpad=0.5, columnspacing=1.2, borderaxespad=0, frameon=False)   # V10: centred, 1.2 spacing (fits 172 mm)
OUT = os.path.join(ROOT, "docs", "figures", "nar_figS6_mgcn_v10")
S.save(fig, OUT)
for ds, name in DSN:
    g = G[ds]; A = [np.asarray(e["epoch_ari"]) for e in g]
    print(f"{name}: n={len(g)} selected epochs {sorted(int(np.argmax(a)) for a in A)}  mean selected {np.mean([a.max() for a in A]):.3f}  mean final {np.mean([a[-1] for a in A]):.3f}")
