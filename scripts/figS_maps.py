"""Supplementary Figure S3 of manuscript V11 (breast cancer and Stereo-seq maps): copy of scripts/make_figS3_maps_v10.py with figstyle.
Maps, titles, ARIs and size are those of V10. V11 drawing changes only:
  S9-2  Sclerotome (Stereo-seq) is Okabe-Ito orange #E69F00 instead of black (black read as missing or as an outline); the Figure 1A
        embryo map uses the same colour (scripts/fig_pipeline.py).
  S9-3  panel A has a grouped key: one entry per class type (DCIS/LCIS, Healthy, IDC, Tumour edge) showing its shades in class order
        (1 at the left), plus "No annotation"; it replaces the 21-swatch key.
  Titles without commas: "Breast cancer block A section 1 (10x Visium)", "Mouse embryo E9.5 E1S1 (Stereo-seq)".
V10 notes: six maps of 25.8 mm with 3 mm gaps, spanning x = 1 to 171 mm; the per-spot labels behind the archived figure
(docs/figures/nar_figS_maps_new.pdf) are not on this server, so its 12 raster maps are extracted and recoloured pixel by pixel.
python scripts/figS_maps.py -> docs/figures/figS_maps.pdf|png"""
import os, sys, subprocess, tempfile, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle as S
plt = S.plt
import matplotlib
from matplotlib.patches import Patch, Rectangle
from PIL import Image
from spatialbench.data import load_section
S.setup()
FIGD = os.path.join(ROOT, "docs", "figures")
PT_PER_MM = 72 / 25.4
TAB20 = [matplotlib.colors.to_hex(c) for c in plt.get_cmap("tab20").colors]
GREY_OLD = "#e4e3df"
hx = lambda h: np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)], float)


def recolour(rgb, alpha, old, new):
    O = np.stack([hx(c) for c in old]); N = np.stack([hx(c) for c in new])
    k = ((rgb[:, :, None, :].astype(float) - O[None, None]) ** 2).sum(-1).argmin(-1)
    out = np.zeros(rgb.shape[:2] + (4,), np.uint8); out[..., :3] = N[k]; out[..., 3] = alpha
    return out


def names_of(ds, sec):
    a = load_section(ds, sec); return sorted({v for v in a.obs["ground_truth"] if isinstance(v, str)})


def ax_mm(fig, x, y, w, h):
    W, H = fig.get_size_inches() / S.MM
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def text_mm(fig, x, y, s, **kw):
    W, H = fig.get_size_inches() / S.MM
    return fig.text(x / W, 1 - y / H, s, **kw)


def title2(ax, l1, l2, gap_mm=1.0):
    """Two-line map title (NG-9) on fixed baselines; the lower line's descenders 1 mm above the map."""
    b2 = gap_mm * PT_PER_MM + 0.22 * S.PT_LABEL
    for s_, b in ((l2, b2), (l1, b2 + 1.15 * S.PT_LABEL)):
        ax.annotate(s_, xy=(0.5, 1), xycoords="axes fraction", xytext=(0, b), textcoords="offset points", ha="center", va="baseline",
                    fontsize=S.PT_LABEL, annotation_clip=False)


nb, ns = names_of("brca", "block_a_1"), names_of("stereo", "E9.5_E1S1")
RAMPS = {"DCIS/LCIS": ["#3F007D", "#6A51A3", "#9E9AC8", "#BCBDDC", "#DADAEB"], "Healthy": ["#006D2C", "#74C476"],
         "IDC": ["#67000D", "#A50F15", "#CB181D", "#EF3B2C", "#FB6A4A", "#FC9272", "#FCBBA1"],
         "Tumor_edge": ["#08306B", "#08519C", "#2171B5", "#4292C6", "#6BAED6", "#9ECAE1"]}
cnt, newb = {}, []
for n_ in nb:
    g = n_.rsplit("_", 1)[0]; i = cnt.get(g, 0); cnt[g] = i + 1; newb.append(RAMPS[g][i])
TOL12 = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#AA4499", "#882255", "#6699CC", "#AA7744", "#E69F00"]   # V11: Sclerotome orange (S9-2)
news = TOL12[:len(ns)]
tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", os.path.join(ROOT, "..", "tmp")))
subprocess.run(["pdfimages", "-png", os.path.join(FIGD, "nar_figS_maps_new.pdf"), os.path.join(tmp, "m")], check=True)
files = sorted(glob.glob(os.path.join(tmp, "m-*.png")))
imgs = [(np.asarray(Image.open(files[i]).convert("RGB")), np.asarray(Image.open(files[i + 1]))) for i in range(0, len(files), 2)]
for f in files: os.remove(f)
os.rmdir(tmp)
assert len(imgs) == 12, len(imgs)
TIT = [[("Annotation", "Pathology regions"), ("Linear diffusion", "ARI 0.53"), ("BASS", "ARI 0.61"), ("BANKSY λ = 0.8", "ARI 0.63"),
        ("SpaGCN", "ARI 0.57"), ("GraphST", "ARI 0.53")],
       [("Annotation", "Tissues"), ("Linear diffusion", "ARI 0.27"), ("BASS", "ARI 0.29"), ("BANKSY λ = 0.8", "ARI 0.32"),
        ("SpaGCN", "ARI 0.36"), ("GraphST", "ARI 0.30")]]
KEY = dict(frameon=False, fontsize=S.PT_LABEL, handlelength=2.5 * PT_PER_MM / S.PT_LABEL, handleheight=2.5 * PT_PER_MM / S.PT_LABEL,
           handletextpad=0.5, borderaxespad=0, borderpad=0, labelspacing=0.3, columnspacing=1.2)
TITLE_MM, GAP = 7.2, 3.0; W_MAP = (170.0 - 5 * GAP) / 6      # V10: 25.8 mm maps (V9 28.0, gaps 3.0)
HF = 122.0
BLANK = "#FFFFFF"; BLANK_KEY = dict(fc=BLANK, ec="#999999", lw=0.25)   # no annotation: white in the maps, outlined white swatch in the keys (as in fig_maps.py)
fig = S.figure(HF); W_, H_ = fig.get_size_inches() / S.MM
rows = [(TAB20[:len(nb)], newb, nb, "Breast cancer block A section 1 (10x Visium)", 7),
        (TAB20[:len(ns)], news, ns, "Mouse embryo E9.5 E1S1 (Stereo-seq)", 7)]
assert ns[-1] == "Sclerotome" and news[-1] == "#E69F00", ns


def grouped_key(y_top, groups, sw=2.5, gap_sw=1.5, gap_grp=5.0):
    """One-row key centred on the page: per group its swatches side by side (class order, 1 at the left), then its label.
    Returns the bottom of the row in mm from the top."""
    REN = fig.canvas.get_renderer()
    def tw(s_):
        t = text_mm(fig, 0, 0, s_, fontsize=S.PT_LABEL); w_ = t.get_window_extent(REN).width / fig.dpi / S.MM; t.remove(); return w_
    widths = [len(c) * sw + gap_sw + tw(lab_) for c, lab_ in groups]
    x = 1.0 + (170.0 - (sum(widths) + gap_grp * (len(groups) - 1))) / 2
    for (cols, lab_), w_ in zip(groups, widths):
        for k, c in enumerate(cols):
            fig.patches.append(Rectangle(((x + k * sw) / W_, 1 - (y_top + sw) / H_), sw / W_, sw / H_, transform=fig.transFigure,
                                         **(BLANK_KEY if c == BLANK else dict(fc=c, ec="white", lw=0.3)), figure=fig))
        text_mm(fig, x + len(cols) * sw + gap_sw, y_top + sw / 2, lab_, fontsize=S.PT_LABEL, va="center_baseline")
        x += w_ + gap_grp
    return y_top + sw
y = 1.0
for r, (old, new, nm, title, ncol) in enumerate(rows):
    S.letter(fig, 1.0, y, "AB"[r]); text_mm(fig, 5.5, y + 0.25, title, fontsize=S.PT_TITLE, fontweight="bold", va="top")
    asp = imgs[6 * r][0].shape[0] / imgs[6 * r][0].shape[1]; h = W_MAP * asp
    top = y + 5.0 + TITLE_MM
    for c in range(6):
        ax = ax_mm(fig, 1.0 + c * (W_MAP + GAP), top, W_MAP, h)
        ax.imshow(recolour(*imgs[6 * r + c], old + [GREY_OLD], new + [BLANK]), interpolation="nearest", aspect="auto"); ax.axis("off")
        title2(ax, *TIT[r][c])
    lab = [n_.replace("_", " ").replace("Tumor edge", "Tumour edge") for n_ in nm]
    if r == 0:                                    # V11 (S9-3): grouped key, one entry per class type
        grp = list(dict.fromkeys(n_.rsplit("_", 1)[0] for n_ in nm))
        groups = []
        for g_ in grp:
            idx = [i for i, n_ in enumerate(nm) if n_.rsplit("_", 1)[0] == g_]
            nums = [int(nm[i].rsplit("_", 1)[1]) for i in idx]
            assert nums == list(range(1, len(idx) + 1)), (g_, nums)          # ramp order = class number order
            groups.append(([new[i] for i in idx], f"{g_.replace('Tumor_edge', 'Tumour edge')} 1–{len(idx)}"))
        groups.append(([BLANK], "No annotation"))
        yb = grouped_key(top + h + 1.5, groups)
        y = yb + 3.0
        print(f"panel A: maps {W_MAP:.1f} x {h:.1f} mm, grouped key ends at {yb:.1f} mm")
        continue
    lg = fig.legend(handles=[Patch(color=c, lw=0) for c in new] + [Patch(**BLANK_KEY)], labels=lab + ["No annotation"],
                    loc="upper center", ncol=ncol, bbox_to_anchor=(0.5, 1 - (top + h + 1.5) / H_), **KEY)
    fig.canvas.draw()
    bb = lg.get_window_extent(); y = (fig.get_size_inches()[1] * fig.dpi - bb.y0) / fig.dpi / S.MM + 2.0   # next panel 2 mm below key
    print(f"panel {'AB'[r]}: maps {W_MAP:.1f} x {h:.1f} mm, key {bb.width / fig.dpi / S.MM:.1f} mm wide, ends at {y - 2.0:.1f} mm")
fig.canvas.draw()
small = [t.get_text() for t in fig.findobj(plt.Text) if t.get_text().strip() and t.get_fontsize() < S.PT_LABEL]
assert not small, small
S.save(fig, os.path.join(FIGD, "figS_maps")); plt.close(fig)
print("breast classes", len(nb), "stereo tissues", len(ns))
