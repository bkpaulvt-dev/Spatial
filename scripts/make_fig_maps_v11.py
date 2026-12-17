"""Manuscript V11: copy of scripts/make_fig_maps_v10.py (Figure 6 and Supplementary Figure S5) with the fixes of the one-week plan;
data, numbers and layout otherwise unchanged. Writes docs/figures/nar_fig_maps_v11.pdf/.png and nar_figS_misassigned_v11.pdf/.png.
- V10-F6-1 / F6-1: spots and cells without annotation are white in every map of both figures (V10: #E6E6E6 in Figure 6, #F7F7F7 in
  S5), and their key swatch is white with a 0.25 pt #999999 outline in both keys; correct spots in S5 keep #D9D9D9.
- F6-2: B title "Held-out Allen MERFISH section ABCA1-085" (V10 "... (held out; one hemisphere, midline on the right)"; both are in
  the legends), in Figure 6 and in S5.
- V10-G2: letters unchanged (x = 1.0 mm, first-row top as in V10).

V10 notes: Manuscript V10: copy of scripts/make_fig_maps_v9.py rebuilt at 172 mm wide (figstyle_v10; co-author, 11 Dec: 172 mm, text at true
8 pt, natural size). Content spans 170 mm (x = 1 to 171 mm) plus the 1 mm save margins. Layout changes only, data and numbers unchanged:
main figure (file fig5, Figure 6 in the text): DLPFC maps 26 mm wide (V9 27), layer key 4 mm right of them; Allen maps 26 mm (V9 27)
with (170 - 6 x 26) / 5 = 2.8 mm gaps (V9 4.2); S5: DLPFC unchanged (22 mm maps, 5 mm gaps), Allen maps 23 mm with (169 - 6 x 23) / 5 =
6.2 mm gaps (V9 8.6).

V9 notes: Figure 5 (domain maps) and Supplementary Figure S5 (misassigned spots and cells) of manuscript V9, per the V8 to-do PDF:
style spec (Arial, 8/9/10 pt, built at 185 mm, 1 mm margins via figstyle_v9.save), NG-7 (sentence case), NG-9 (two-line map titles:
method name, then "ARI 0.59" or "23% misassigned"), F5-N1 (CCF colours of figstyle_v9: HY #66CCAA, cm #DCEFF8, mfbs #B784C7; five direct
labels with a white halo), F5-N3 (spots and cells without annotation drawn in one grey and named in the key), S-3 (annotation map in the
first slot of S5), S5 at most 150 mm tall.
F5-N2: the straight right edge of every Allen MERFISH map is the midline. In the released Zhuang-ABCA-1 data the CCF left-right
coordinate (ccf_coordinates.csv, z) ends at 5.875 mm in every one of the 129 registered sections (CCF midline 5.7 mm), and the section
x coordinate used for the maps follows it (Pearson r = 0.997 on ABCA1-085; max 5.872 mm); the maps are drawn with a margin on all sides,
so nothing is cut by an axis limit. The sections are hemisections (one hemisphere and about 0.2 mm across the midline).
Local palette change: figstyle_v9.CCF gives OLF and HPF the same colour (#88CCEE); both are domains of ABCA1-085, so OLF is drawn in Tol
muted wine #882255 here (flagged to the figure owner).
DLPFC: the per-spot labels behind the archived figure (docs/figures/nar_fig5_maps.pdf) are not on this server, so its 19 raster maps are
extracted (pdfimages) and recoloured pixel by pixel (as scripts/make_fig_maps_v8.py); titles and numbers are those of the archived figure.
Allen MERFISH: recomputed from results/newdata_runs and results/review_runs as scripts/make_fig_maps_v8.py.
Writes docs/figures/nar_fig5_maps_v10.pdf/.png and docs/figures/nar_figS5_misassigned_v10.pdf/.png.
python scripts/make_fig_maps_v10.py"""
import os, sys, subprocess, tempfile, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v11 as S
plt = S.plt
from matplotlib.patches import Patch
import matplotlib.patheffects as pe
from PIL import Image
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import adjusted_rand_score
from spatialbench.data import load_section
S.setup()
FIGD = os.path.join(ROOT, "docs", "figures")
PT_PER_MM = 72 / 25.4


# ---------------- layout helpers (mm from the figure's top-left corner)
def ax_mm(fig, x, y, w, h):
    W, H = fig.get_size_inches() / S.MM
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def text_mm(fig, x, y, s, **kw):
    W, H = fig.get_size_inches() / S.MM
    return fig.text(x / W, 1 - y / H, s, **kw)


def heading(fig, y, letter, s):
    """Panel letter (10 pt bold) and panel title (9 pt bold) on one baseline."""
    S.letter(fig, 1.0, y, letter)
    text_mm(fig, 6.0, y + 0.25, s, fontsize=S.PT_TITLE, fontweight="bold", va="top", ha="left")


def title2(ax, l1, l2, gap_mm=1.0):
    """Two-line map title (NG-9): method name, then the number; both lines on fixed baselines (descenders do not shift them), the lower
    one's descenders 1 mm above the map."""
    b2 = gap_mm * PT_PER_MM + 0.22 * S.PT_LABEL
    for s_, b in ((l2, b2), (l1, b2 + 1.15 * S.PT_LABEL)):
        ax.annotate(s_, xy=(0.5, 1), xycoords="axes fraction", xytext=(0, b), textcoords="offset points", ha="center", va="baseline",
                    fontsize=S.PT_LABEL, annotation_clip=False)


TITLE_MM = 7.2      # height reserved for a two-line 8 pt title plus its 1 mm gap

# ---------------- DLPFC: recolour the archived rasters
OLD_LAYER = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#8c510a", "#3a3a3a", "#e4e3df"]
OLD_ERR = ["#d7301f", "#c9c9c6", "#f1f0ec"]
DL_TITLES = [("BASS", 0.60), ("GraphST", 0.60), ("Linear diffusion", 0.59), ("STAGATE", 0.58), ("HiSTaR", 0.54), ("SEDR", 0.52),
             ("SpaGCN", 0.46), ("BANKSY λ = 0.8", 0.45), ("NichePCA", 0.30)]
DL_WRONG = [23, 24, 27, 24, 32, 36, 39, 35, 51]
hx = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float)


def recolour(rgb, alpha, old, new):
    O = np.stack([hx(c) for c in old]); N = np.stack([hx(c) for c in new])
    k = ((rgb[:, :, None, :].astype(float) - O[None, None]) ** 2).sum(-1).argmin(-1)
    out = np.zeros(rgb.shape[:2] + (4,), np.uint8); out[..., :3] = N[k]; out[..., 3] = alpha
    return out


tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", os.path.join(ROOT, "..", "tmp")))
subprocess.run(["pdfimages", "-png", os.path.join(FIGD, "nar_fig5_maps.pdf"), os.path.join(tmp, "m")], check=True)
files = sorted(glob.glob(os.path.join(tmp, "m-*.png")))
imgs = [(np.asarray(Image.open(files[i]).convert("RGB")), np.asarray(Image.open(files[i + 1]))) for i in range(0, len(files), 2)]
for f in files: os.remove(f)
os.rmdir(tmp)
assert len(imgs) == 19, len(imgs)


def fit(img, pal):
    rgb, al = img; px = rgb[al > 128].reshape(-1, 3).astype(float); O = np.stack([hx(c) for c in pal])
    return float(np.sqrt(((px[:, None, :] - O[None]) ** 2).sum(-1).min(1)).mean())


for k in range(9):   # matplotlib wrote annotation, nine prediction maps, nine error maps: check each against its palette
    assert fit(imgs[1 + k], OLD_LAYER) < fit(imgs[1 + k], OLD_ERR) and fit(imgs[10 + k], OLD_ERR) < fit(imgs[10 + k], OLD_LAYER), k
DL_ASPECT = imgs[0][0].shape[0] / imgs[0][0].shape[1]          # height / width of the archived rasters

# ---------------- Allen MERFISH (as make_fig_maps_v8.py)
SEC = "ABCA1-085"
LABA = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "banksy_l0.8": "BANKSY λ = 0.8",
        "stagate": "STAGATE", "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "bass": "BASS", "mender": "MENDER", "cellcharter": "CellCharter"}
SRC = {m: "newdata_runs" for m in LABA}; SRC.update(mender="review_runs", cellcharter="review_runs")
CCF = dict(S.CCF); CCF["OLF"] = "#882255"          # figstyle_v9 gives OLF and HPF the same colour; both are domains here
CCF_ORDER = ["Isocortex", "OLF", "HPF", "CTXsp", "STR", "PAL", "TH", "HY", "MB", "cm", "lfbs", "mfbs", "VL"]   # CCF ontology order
a = load_section("allenmerfish", SEC); y = a.obs["ground_truth"].to_numpy(dtype=object); C = np.asarray(a.obsm["spatial"], float)
keep = np.array([isinstance(v, str) and v not in ("nan", "") for v in y])
names = sorted({v for v in y[keep]}, key=CCF_ORDER.index)
assert len({CCF[n] for n in names}) == len(names), "two domains share a colour"
code = {n: i for i, n in enumerate(names)}; t = np.array([code.get(v, -1) if k else -1 for v, k in zip(y, keep)]); K = len(names)
pal = [CCF[n] for n in names]
res = []
for m in LABA:
    f = os.path.join(ROOT, "results", SRC[m], f"allenmerfish__{SEC}__{m}__s0.npz")
    if not os.path.exists(f): print("missing", f); continue
    p = np.load(f, allow_pickle=True)["labels"]; pu = np.unique(p[keep]); M = np.array([[np.sum((p == c) & (t == k)) for k in range(K)] for c in pu])
    r, c_ = linear_sum_assignment(-M); mp = {pu[i]: c_[j] for j, i in enumerate(r)}
    res.append((m, np.array([mp.get(v, -1) for v in p]), adjusted_rand_score(t[keep], p[keep])))
res.sort(key=lambda r_: -r_[2])
X, Y = C[:, 0], -C[:, 1]
PADX, PADY = 0.02 * np.ptp(X), 0.02 * np.ptp(Y)                 # margin on all sides: the straight right edge is the data (midline)
XL, YL = (X.min() - PADX, X.max() + PADX), (Y.min() - PADY, Y.max() + PADY)
AL_ASPECT = (YL[1] - YL[0]) / (XL[1] - XL[0])
print("Allen x range (mm)", X.min().round(3), X.max().round(3), "cells", len(X), "annotated", int(keep.sum()))


def scat(ax, col, s=0.2):
    ax.scatter(X, Y, c=col, s=s, lw=0, rasterized=True)
    ax.set_xlim(*XL); ax.set_ylim(*YL); ax.set_aspect("auto"); ax.axis("off")


def show(ax, im):
    ax.imshow(im, interpolation="nearest", aspect="auto"); ax.axis("off")


def grid(fig, x0, y0, w, h, ncol, nrow, gapx, gapy=2.0):
    """Axes for nrow x ncol maps; each row has TITLE_MM above its maps. Returns the axes (row-major) and the bottom (mm)."""
    axs = []
    for r in range(nrow):
        top = y0 + r * (TITLE_MM + h + gapy) + TITLE_MM
        for c in range(ncol):
            axs.append(ax_mm(fig, x0 + c * (w + gapx), top, w, h))
    return axs, y0 + nrow * (TITLE_MM + h) + (nrow - 1) * gapy


f2 = lambda v: f"{v:.2f}"
KEY = dict(frameon=False, fontsize=S.PT_LABEL, handlelength=2.5 * PT_PER_MM / S.PT_LABEL, handleheight=2.5 * PT_PER_MM / S.PT_LABEL,
           handletextpad=0.5, borderaxespad=0, borderpad=0)
HALO = [pe.withStroke(linewidth=1.0, foreground="white")]     # 0.5 pt of white around each glyph
BLANK = "#FFFFFF"               # V11 (F6-1): no annotation = white in the maps ...
BLANK_KEY = dict(fc=BLANK, ec="#999999", lw=0.25)               # ... and a white swatch with a 0.25 pt #999999 outline in the keys
BTITLE = "Held-out Allen MERFISH section ABCA1-085"             # V11 (F6-2): no semicolon; hemisphere and midline are in the legends

# ================= Figure 5
HF = 171.0
fig = S.figure(HF)
heading(fig, 1.0, "A", "DLPFC section 151673")
wA = 26.0; hA = wA * DL_ASPECT                                  # V10: 26 mm (V9 27)
axA, botA = grid(fig, 1.0, 6.5, wA, hA, 5, 2, gapx=3.0)
ann = recolour(*imgs[0], OLD_LAYER, S.LAYERS + [BLANK])
show(axA[0], ann); title2(axA[0], "Annotation", "Manual layers")
for k, (ax, (nm, ari)) in enumerate(zip(axA[1:], DL_TITLES)):
    show(ax, recolour(*imgs[1 + k], OLD_LAYER, S.LAYERS + [BLANK])); title2(ax, nm, f"ARI {f2(ari)}")
W_, H_ = fig.get_size_inches() / S.MM
xk = 1.0 + 5 * wA + 4 * 3.0 + 4.0
lg = fig.legend(handles=[Patch(color=c, lw=0) for c in S.LAYERS] + [Patch(**BLANK_KEY)],
                labels=["L1", "L2", "L3", "L4", "L5", "L6", "WM", "No annotation"], loc="center left",
                bbox_to_anchor=(xk / W_, 1 - (6.5 + (botA - 6.5) / 2) / H_), title="Layer", labelspacing=0.45, **KEY)
lg._legend_box.align = "left"
yB = botA + 2.0
heading(fig, yB, "B", BTITLE)
wB = 26.0; hB = wB * AL_ASPECT                                  # V10: 26 mm (V9 27), maps span x = 1 to 171 mm
axB, botB = grid(fig, 1.0, yB + 5.5, wB, hB, 6, 2, gapx=(170.0 - 6 * wB) / 5)
scat(axB[0], [pal[v] if v >= 0 else BLANK for v in t]); title2(axB[0], "Annotation", "CCF divisions")
sizes = sorted(((np.sum(t == k), k) for k in range(K)), reverse=True)[:5]
from scipy.ndimage import uniform_filter
ex, ey = np.linspace(*XL, 41), np.linspace(*YL, 41)
tot = uniform_filter(np.histogram2d(X, Y, bins=[ex, ey])[0], size=5, mode="constant")
LABEL_XY = {}
for _, k in sizes:          # direct labels on the five largest divisions, in the bin (0.13 mm) with most of the division's cells within
    own = uniform_filter(np.histogram2d(X[t == k], Y[t == k], bins=[ex, ey])[0], size=5, mode="constant")   # 5 x 5 bins that are >= 85% it
    sc = np.where(own >= 0.85 * np.maximum(tot, 1e-9), own, 0)
    hw = 0.5 * len(names[k]) * 0.55 * S.PT_LABEL / PT_PER_MM * (XL[1] - XL[0]) / wB     # half the label width in data units
    cx = (ex[:-1] + ex[1:]) / 2; sc[(cx - hw < X.min()) | (cx + hw > X.max() - 0.1), :] = 0   # whole label inside the tissue's extent
    i, j = np.unravel_index(sc.argmax(), sc.shape)
    LABEL_XY[names[k]] = ((ex[i] + ex[i + 1]) / 2, (ey[j] + ey[j + 1]) / 2)
    axB[0].text(*LABEL_XY[names[k]], names[k], fontsize=S.PT_LABEL, ha="center", va="center", color=S.INK, path_effects=HALO)
for ax, (m, mm, ari) in zip(axB[1:], res):
    scat(ax, [pal[v] if k and v >= 0 else BLANK for v, k in zip(mm, keep)]); title2(ax, LABA[m], f"ARI {f2(ari)}")
lgB = fig.legend(handles=[Patch(color=c, lw=0) for c in pal] + [Patch(**BLANK_KEY)], labels=names + ["No annotation"],
                 loc="upper center", ncol=K + 1, bbox_to_anchor=(0.5, 1 - (botB + 2.0) / H_), columnspacing=1.0, **KEY)
out5 = os.path.join(FIGD, "nar_fig_maps_v11"); S.save(fig, out5); plt.close(fig)

# ================= Supplementary Figure S5: misassigned spots and cells
HS = 146.0
fig = S.figure(HS)
heading(fig, 1.0, "A", "DLPFC section 151673")
wA = 22.0; hA = wA * DL_ASPECT
axA, botA = grid(fig, 2.0, 6.5, wA, hA, 5, 2, gapx=5.0)          # titles ("27% misassigned") are wider than the maps
show(axA[0], recolour(*imgs[0], OLD_LAYER, S.LAYERS + [BLANK])); title2(axA[0], "Annotation", "Manual layers")
for k, (ax, (nm, _), w) in enumerate(zip(axA[1:], DL_TITLES, DL_WRONG)):
    show(ax, recolour(*imgs[10 + k], OLD_ERR, [S.ERR, S.OK, BLANK])); title2(ax, nm, f"{w}% misassigned")
W_, H_ = fig.get_size_inches() / S.MM
xk = 2.0 + 5 * wA + 4 * 5.0 + 5.0
lg = fig.legend(handles=[Patch(color=S.ERR, lw=0), Patch(color=S.OK, lw=0), Patch(**BLANK_KEY)],
                labels=["Misassigned", "Correct", "No annotation"], loc="center left", title="Spot or cell",
                bbox_to_anchor=(xk / W_, 1 - (6.5 + (botA - 6.5) / 2) / H_), labelspacing=0.45, **KEY)
lg._legend_box.align = "left"
yB = botA + 2.0
heading(fig, yB, "B", BTITLE)
wB = 23.0; hB = wB * AL_ASPECT
axB, botB = grid(fig, 2.0, yB + 5.5, wB, hB, 6, 2, gapx=(169.0 - 6 * wB) / 5)   # V10: x = 2 to 171 mm (V9 to 183)
scat(axB[0], [pal[v] if v >= 0 else BLANK for v in t], s=0.15); title2(axB[0], "Annotation", "CCF divisions")
wrong_pct = {}
for ax, (m, mm, ari) in zip(axB[1:], res):
    wrong = keep & (mm != t); wrong_pct[m] = 100 * wrong.sum() / keep.sum()
    scat(ax, [(S.ERR if w else S.OK) if k else BLANK for w, k in zip(wrong, keep)], s=0.15)
    title2(ax, LABA[m], f"{wrong_pct[m]:.0f}% misassigned")
outS5 = os.path.join(FIGD, "nar_figS_misassigned_v11"); S.save(fig, outS5); plt.close(fig)
print("Fig 5 bottom (mm)", round(botB + 6, 1), "S5 bottom (mm)", round(botB, 1))
print("Allen ARI:", [(LABA[m], round(a_, 3)) for m, _, a_ in res])
print("Allen misassigned %:", {LABA[m]: round(v, 1) for m, v in wrong_pct.items()})
print("largest divisions:", [names[k] for _, k in sizes], "| key order:", names)
