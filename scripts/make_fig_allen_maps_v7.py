"""Manuscript V7: domain maps on the held-out Allen MERFISH section ABCA1-085 (the middle of the three sections chosen by the fixed
anterior-posterior rule; seed 0; each method's own clustering), now with MENDER and CellCharter, which had higher mean ARI than linear
diffusion over the three sections. Two files:
  docs/figures/nar_fig_allen_maps_v7.pdf  (main figure, panel B: annotation and 11 methods, ordered by ARI)
  docs/figures/nar_figS_allen_misassigned_v7.pdf  (supplementary figure: where each partition disagrees with the CCF divisions)
Palette (V7 figure plan): CCF divisions in Paul Tol's muted scheme without its wine step, fibre tracts in 30% tints; misassigned #8E0152,
correct #D9D9D9, no annotation #F7F7F7. Built at the text width (171.7 mm), Liberation Sans (metric-compatible with Arial).
Reads results/newdata_runs/allenmerfish__ABCA1-085__<method>__s0.npz (original methods) and results/review_runs/... (MENDER, CellCharter).
python scripts/make_fig_allen_maps_v7.py"""
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from spatialbench.data import load_section

CM = 1 / 2.54; WIDTH = 17.17 * CM
plt.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7, "pdf.fonttype": 42, "savefig.dpi": 600})
LAB = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "banksy_l0.8": "BANKSY λ = 0.8",
       "stagate": "STAGATE", "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "bass": "BASS", "mender": "MENDER", "cellcharter": "CellCharter"}
SRC = {m: "newdata_runs" for m in LAB}; SRC.update(mender="review_runs", cellcharter="review_runs")
TOL = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#AA4499"]
TINT = {"cm": "#B2D5E8", "lfbs": "#F8E2B2", "mfbs": "#D4B2E2"}
FULL = {"CTXsp": "cortical subplate", "HPF": "hippocampal formation", "HY": "hypothalamus", "OLF": "olfactory areas", "STR": "striatum",
        "TH": "thalamus", "VL": "lateral ventricle", "cm": "cranial nerves", "lfbs": "lateral forebrain bundle system",
        "mfbs": "medial forebrain bundle system", "PAL": "pallidum", "MB": "midbrain", "Isocortex": "isocortex"}
ERR, OK, NONE = "#8E0152", "#D9D9D9", "#F7F7F7"
SEC = "ABCA1-085"

a = load_section("allenmerfish", SEC); y = a.obs["ground_truth"].to_numpy(dtype=object); C = np.asarray(a.obsm["spatial"], float)
keep = np.array([isinstance(v, str) and v not in ("nan", "") for v in y]); names = sorted({v for v in y[keep]}, key=lambda n: (n in TINT, n))
code = {n: i for i, n in enumerate(names)}; t = np.array([code.get(v, -1) if k else -1 for v, k in zip(y, keep)]); K = len(names)
it = iter(TOL); pal = [TINT[n] if n in TINT else next(it) for n in names]
res = []
for m in LAB:
    f = os.path.join(ROOT, "results", SRC[m], f"allenmerfish__{SEC}__{m}__s0.npz")
    if not os.path.exists(f):
        print("missing", f); continue
    p = np.load(f, allow_pickle=True)["labels"]; pu = np.unique(p[keep]); M = np.array([[np.sum((p == c) & (t == k)) for k in range(K)] for c in pu])
    r, c_ = linear_sum_assignment(-M); mp = {pu[i]: c_[j] for j, i in enumerate(r)}
    res.append((m, np.array([mp.get(v, -1) for v in p]), adjusted_rand_score(t[keep], p[keep])))
res.sort(key=lambda r_: -r_[2])


def draw(ax, col, title, s=0.12):
    ax.scatter(C[:, 0], -C[:, 1], c=col, s=s, lw=0, rasterized=True); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(title, fontsize=7, pad=1.5)


def grid(nrow, ncol, h):
    fig = plt.figure(figsize=(WIDTH, h * CM))
    gs = fig.add_gridspec(nrow, ncol, wspace=0.03, hspace=0.16, left=0.01, right=0.99, top=0.89, bottom=0.09)
    return fig, [fig.add_subplot(gs[r, c]) for r in range(nrow) for c in range(ncol)]


# main figure panel: annotation + 11 partitions
fig, ax = grid(2, 6, 8.0)
draw(ax[0], [pal[v] if v >= 0 else NONE for v in t], "Annotation (CCF)")
for a_, (m, mm, ari) in zip(ax[1:], res):
    draw(a_, [pal[v] if k and v >= 0 else NONE for v, k in zip(mm, keep)], f"{LAB[m]}, {ari:.2f}")
for a_ in ax[1 + len(res):]:
    a_.axis("off")
fig.legend(handles=[Patch(color=pal[i], label=n) for i, n in enumerate(names)], loc="lower center", ncol=min(K, 11), frameon=False, fontsize=7,
           handlelength=1.0, handletextpad=0.4, columnspacing=1.0, bbox_to_anchor=(0.5, 0.0))
fig.text(0.01, 0.995, "Allen MERFISH section ABCA1-085 (held out)", ha="left", va="top", fontsize=8)
fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig_allen_maps_v7.pdf")); fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_fig_allen_maps_v7.png"))
plt.close(fig)

# supplementary figure: misassigned cells
fig, ax = grid(2, 6, 7.4)
ax[0].axis("off")
ax[0].legend(handles=[Patch(color=ERR, label="Misassigned"), Patch(color=OK, label="Correct"), Patch(color=NONE, label="No annotation")],
             loc="center", frameon=False, fontsize=7, title="Cell", title_fontsize=7)
for a_, (m, mm, ari) in zip(ax[1:], res):
    wrong = keep & (mm != t)
    draw(a_, [(ERR if w else OK) if k else NONE for w, k in zip(wrong, keep)], f"{LAB[m]}, {100 * wrong.sum() / keep.sum():.0f}%")
for a_ in ax[1 + len(res):]:
    a_.axis("off")
fig.text(0.01, 0.995, "Allen MERFISH section ABCA1-085 (held out): misassigned cells", ha="left", va="top", fontsize=8)
fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_figS_allen_misassigned_v7.pdf"))
print([(m, round(a_, 3)) for m, _, a_ in res]); print({n: FULL.get(n, n) for n in names})
