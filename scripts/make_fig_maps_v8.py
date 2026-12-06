"""Figure 5 and Supplementary Figure (misassigned cells) of manuscript V8, per the 5 Dec to-do PDF (N3-1 to N3-9, R1-5, G3):
(A) DLPFC section 151673, annotation and nine methods (seed 0, default clustering), layers in the viridis layer palette;
(B) held-out Allen MERFISH section ABCA1-085, CCF divisions (Tol muted, fibre tracts as tints) with direct labels on the annotation map,
annotation and eleven methods. Supplementary figure: misassigned (#8E0152) / correct (#D9D9D9) / no annotation (#F7F7F7), one key.
DLPFC: the per-spot labels behind the archived figure (docs/figures/nar_fig5_maps.pdf, made from results/runs on the machine that ran
the original benchmark) are not on this server, so its 19 raster maps are extracted (pdfimages) and recoloured pixel by pixel from the
old palette to the new one (every pixel holds one of the old palette colours, so the mapping is exact); titles and ARIs are those of the
archived figure. Allen MERFISH: recomputed from results/newdata_runs and results/review_runs as scripts/make_fig_allen_maps_v7.py.
Writes docs/figures/nar_fig5_maps_v8.pdf/.png and docs/figures/nar_figS_misassigned_v8.pdf.
python scripts/make_fig_maps_v8.py"""
import os, sys, subprocess, tempfile, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
from matplotlib.patches import Patch
import matplotlib.patheffects as pe
from PIL import Image
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from spatialbench.data import load_section
S.setup()
FIGD = os.path.join(ROOT, "docs", "figures")

# ---------------- DLPFC: recolour the archived rasters
OLD_LAYER = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#8c510a", "#3a3a3a", "#e4e3df"]
NEW_LAYER = S.LAYERS + [S.NA]
OLD_ERR, NEW_ERR = ["#d7301f", "#c9c9c6", "#f1f0ec"], [S.ERR, S.OK, S.NONE]
DL_TITLES = [("BASS", 0.60), ("GraphST", 0.60), ("Linear diffusion", 0.59), ("STAGATE", 0.58), ("HiSTaR", 0.54), ("SEDR", 0.52),
             ("SpaGCN", 0.46), ("BANKSY λ = 0.8", 0.45), ("NichePCA", 0.30)]
DL_WRONG = [23, 24, 27, 24, 32, 36, 39, 35, 51]
hx = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float)


def recolour(rgb, alpha, old, new):
    O = np.stack([hx(c) for c in old]); N = np.stack([hx(c) for c in new])
    d = ((rgb[:, :, None, :].astype(float) - O[None, None]) ** 2).sum(-1); k = d.argmin(-1)
    out = np.zeros(rgb.shape[:2] + (4,), np.uint8); out[..., :3] = N[k]; out[..., 3] = alpha
    return out


tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", os.path.join(ROOT, "..", "tmp")))
subprocess.run(["pdfimages", "-png", os.path.join(FIGD, "nar_fig5_maps.pdf"), os.path.join(tmp, "m")], check=True)
files = sorted(glob.glob(os.path.join(tmp, "m-*.png")))
imgs = [(np.asarray(Image.open(files[i]).convert("RGB")), np.asarray(Image.open(files[i + 1]))) for i in range(0, len(files), 2)]
assert len(imgs) == 19, len(imgs)
ann = recolour(*imgs[0], OLD_LAYER, NEW_LAYER)
# matplotlib writes images axes by axes: annotation, the nine prediction maps, then the nine error maps
pred = [recolour(*imgs[1 + k], OLD_LAYER, NEW_LAYER) for k in range(9)]
errm = [recolour(*imgs[10 + k], OLD_ERR, NEW_ERR) for k in range(9)]
def fit(img, pal):
    rgb, al = img; px = rgb[al > 128].reshape(-1, 3).astype(float); O = np.stack([hx(c) for c in pal])
    return float(np.sqrt(((px[:, None, :] - O[None]) ** 2).sum(-1).min(1)).mean())
for k in range(9):   # check: prediction maps fit the layer palette, error maps the error palette
    assert fit(imgs[1 + k], OLD_LAYER) < fit(imgs[1 + k], OLD_ERR) and fit(imgs[10 + k], OLD_ERR) < fit(imgs[10 + k], OLD_LAYER), k
for f in files: os.remove(f)
os.rmdir(tmp)

# ---------------- Allen MERFISH (as make_fig_allen_maps_v7.py)
SEC = "ABCA1-085"
LABA = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "banksy_l0.8": "BANKSY λ = 0.8",
        "stagate": "STAGATE", "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "bass": "BASS", "mender": "MENDER", "cellcharter": "CellCharter"}
SRC = {m: "newdata_runs" for m in LABA}; SRC.update(mender="review_runs", cellcharter="review_runs")
TOL = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#AA4499"]
TINT = {"cm": "#B2D5E8", "lfbs": "#F8E2B2", "mfbs": "#D4B2E2"}
a = load_section("allenmerfish", SEC); y = a.obs["ground_truth"].to_numpy(dtype=object); C = np.asarray(a.obsm["spatial"], float)
keep = np.array([isinstance(v, str) and v not in ("nan", "") for v in y]); names = sorted({v for v in y[keep]}, key=lambda n: (n in TINT, n))
code = {n: i for i, n in enumerate(names)}; t = np.array([code.get(v, -1) if k else -1 for v, k in zip(y, keep)]); K = len(names)
it = iter(TOL); pal = [TINT[n] if n in TINT else next(it) for n in names]
res = []
for m in LABA:
    f = os.path.join(ROOT, "results", SRC[m], f"allenmerfish__{SEC}__{m}__s0.npz")
    if not os.path.exists(f): print("missing", f); continue
    p = np.load(f, allow_pickle=True)["labels"]; pu = np.unique(p[keep]); M = np.array([[np.sum((p == c) & (t == k)) for k in range(K)] for c in pu])
    r, c_ = linear_sum_assignment(-M); mp = {pu[i]: c_[j] for j, i in enumerate(r)}
    res.append((m, np.array([mp.get(v, -1) for v in p]), adjusted_rand_score(t[keep], p[keep])))
res.sort(key=lambda r_: -r_[2])


def scat(ax, col, title, s=0.12):
    ax.scatter(C[:, 0], -C[:, 1], c=col, s=s, lw=0, rasterized=True); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title, fontsize=7, fontweight="normal", pad=1.5)


def show(ax, im, title):
    ax.imshow(im, interpolation="nearest"); ax.axis("off"); ax.set_title(title, fontsize=7, fontweight="normal", pad=1.5)


f2 = lambda v: f"{v:.2f}"
# ================= Figure 5
H = 17.4
fig = plt.figure(figsize=(S.WIDTH, H * S.CM))
fy = lambda cm: 1 - cm / H
gA = fig.add_gridspec(2, 5, left=0.01, right=0.80, top=fy(0.9), bottom=fy(8.3), wspace=0.04, hspace=0.14)
axA = [fig.add_subplot(gA[r, c]) for r in range(2) for c in range(5)]
show(axA[0], ann, "Annotation")
for ax, im, (nm, ari) in zip(axA[1:], pred, DL_TITLES):
    show(ax, im, f"{nm}, {f2(ari)}")
fig.text(0.035, fy(0.12), "DLPFC section 151673", fontsize=8, va="top", ha="left")
lgA = fig.legend(handles=[Patch(color=c) for c in S.LAYERS] + [Patch(color=S.NA)], labels=["L1", "L2", "L3", "L4", "L5", "L6", "WM", "no annotation"],
                 loc="center left", bbox_to_anchor=(0.815, fy(4.6)), frameon=False, fontsize=7, handlelength=1.2, handleheight=0.8,
                 handletextpad=0.6, labelspacing=0.35, title="Layer", title_fontsize=7)
lgA._legend_box.align = "left"
gB = fig.add_gridspec(2, 6, left=0.01, right=0.99, top=fy(9.75), bottom=fy(16.05), wspace=0.03, hspace=0.16)
axB = [fig.add_subplot(gB[r, c]) for r in range(2) for c in range(6)]
scat(axB[0], [pal[v] if v >= 0 else S.NONE for v in t], "Annotation (CCF)")
# direct labels for the five largest regions
sizes = sorted(((np.sum(t == k), k) for k in range(K)), reverse=True)[:5]
for _, k in sizes:
    P = C[t == k]; cx, cy = np.median(P[:, 0]), -np.median(P[:, 1])
    j = np.argmin((P[:, 0] - cx) ** 2 + (-P[:, 1] - cy) ** 2); cx, cy = P[j, 0], -P[j, 1]
    axB[0].text(cx, cy, names[k], fontsize=7, ha="center", va="center", color=S.INK, path_effects=[pe.withStroke(linewidth=1.0, foreground="white")])
for ax, (m, mm, ari) in zip(axB[1:], res):
    scat(ax, [pal[v] if k and v >= 0 else S.NONE for v, k in zip(mm, keep)], f"{LABA[m]}, {f2(ari)}")
fig.text(0.035, fy(9.0), "Allen MERFISH section ABCA1-085 (held out)", fontsize=8, va="top", ha="left")
fig.legend(handles=[Patch(color=pal[i]) for i in range(K)] + [Patch(color=S.NONE)], labels=names + ["none"], loc="lower center", ncol=K + 1,
           frameon=False, fontsize=7, handlelength=1.2, handleheight=0.8, handletextpad=0.4, columnspacing=0.9, bbox_to_anchor=(0.5, 0.0))
S.letter(fig, 0.004, fy(0.12) + 0.004, "A"); S.letter(fig, 0.004, fy(9.0) + 0.004, "B")
fig.savefig(os.path.join(FIGD, "nar_fig5_maps_v8.pdf")); fig.savefig(os.path.join(FIGD, "nar_fig5_maps_v8.png")); plt.close(fig)

# ================= Supplementary figure: misassigned spots and cells
H = 15.2
fig = plt.figure(figsize=(S.WIDTH, H * S.CM))
fy = lambda cm: 1 - cm / H
gA = fig.add_gridspec(2, 5, left=0.01, right=0.80, top=fy(0.9), bottom=fy(7.6), wspace=0.04, hspace=0.14)
axA = [fig.add_subplot(gA[r, c]) for r in range(2) for c in range(5)]
axA[0].axis("off")
for ax, im, (nm, _), w in zip(axA[1:], errm, DL_TITLES, DL_WRONG):
    show(ax, im, f"{nm}, {w}%")
fig.legend(handles=[Patch(color=S.ERR), Patch(color=S.OK), Patch(color=S.NONE, ec="#BBBBBB", lw=0.3)], labels=["Misassigned", "Correct", "No annotation"],
           loc="center left", bbox_to_anchor=(0.815, fy(4.2)), frameon=False, fontsize=7, handlelength=1.2, handleheight=0.8, title="Spot or cell",
           title_fontsize=7, labelspacing=0.35)
fig.text(0.035, fy(0.12), "DLPFC section 151673", fontsize=8, va="top", ha="left")
gB = fig.add_gridspec(2, 6, left=0.01, right=0.99, top=fy(8.75), bottom=fy(15.0), wspace=0.03, hspace=0.16)
axB = [fig.add_subplot(gB[r, c]) for r in range(2) for c in range(6)]
axB[0].axis("off")
for ax, (m, mm, ari) in zip(axB[1:], res):
    wrong = keep & (mm != t)
    scat(ax, [(S.ERR if w else S.OK) if k else S.NONE for w, k in zip(wrong, keep)], f"{LABA[m]}, {100 * wrong.sum() / keep.sum():.0f}%")
fig.text(0.035, fy(8.0), "Allen MERFISH section ABCA1-085 (held out)", fontsize=8, va="top", ha="left")
S.letter(fig, 0.004, fy(0.12) + 0.004, "A"); S.letter(fig, 0.004, fy(8.0) + 0.004, "B")
fig.savefig(os.path.join(FIGD, "nar_figS_misassigned_v8.pdf")); fig.savefig(os.path.join(FIGD, "nar_figS_misassigned_v8.png")); plt.close(fig)
print([(m, round(a_, 3)) for m, _, a_ in res]); print("largest regions:", [names[k] for _, k in sizes])
