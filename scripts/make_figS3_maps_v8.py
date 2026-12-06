"""Supplementary Figure (breast cancer and Stereo-seq maps) of manuscript V8, per the 5 Dec to-do PDF (FS-6, N-S2): legends for the
annotated classes, breast cancer classes grouped by type in one hue family each (DCIS/LCIS, healthy, IDC, tumour edge), 7 pt text,
built at the text width. The per-spot labels behind the archived figure (docs/figures/nar_figS_maps_new.pdf, made from results/runs on
the machine that ran the benchmark) are not on this server, so its 12 raster maps are extracted and recoloured pixel by pixel (each class
had its own tab20 colour: 20 breast cancer classes, 12 Stereo-seq tissues, so the mapping is one to one); titles and ARIs are those of the
archived figure; class names from spatialbench.data.load_section (sorted, as in the original script).
python scripts/make_figS3_maps_v8.py"""
import os, sys, subprocess, tempfile, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
import matplotlib
from matplotlib.patches import Patch
from PIL import Image
from spatialbench.data import load_section
S.setup()
FIGD = os.path.join(ROOT, "docs", "figures")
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


nb, ns = names_of("brca", "block_a_1"), names_of("stereo", "E9.5_E1S1")
RAMPS = {"DCIS/LCIS": ["#3F007D", "#6A51A3", "#9E9AC8", "#BCBDDC", "#DADAEB"], "Healthy": ["#006D2C", "#74C476"],
         "IDC": ["#67000D", "#A50F15", "#CB181D", "#EF3B2C", "#FB6A4A", "#FC9272", "#FCBBA1"],
         "Tumor_edge": ["#08306B", "#08519C", "#2171B5", "#4292C6", "#6BAED6", "#9ECAE1"]}
cnt = {}
newb = []
for n_ in nb:
    g = n_.rsplit("_", 1)[0]; i = cnt.get(g, 0); cnt[g] = i + 1; newb.append(RAMPS[g][i])
TOL12 = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#AA4499", "#882255", "#6699CC", "#AA7744", "#000000"]
news = TOL12[:len(ns)]
tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", os.path.join(ROOT, "..", "tmp")))
subprocess.run(["pdfimages", "-png", os.path.join(FIGD, "nar_figS_maps_new.pdf"), os.path.join(tmp, "m")], check=True)
files = sorted(glob.glob(os.path.join(tmp, "m-*.png")))
imgs = [(np.asarray(Image.open(files[i]).convert("RGB")), np.asarray(Image.open(files[i + 1]))) for i in range(0, len(files), 2)]
for f in files: os.remove(f)
os.rmdir(tmp)
assert len(imgs) == 12, len(imgs)
TIT = [["Annotation", "Linear diffusion, 0.53", "BASS, 0.61", "BANKSY λ = 0.8, 0.63", "SpaGCN, 0.57", "GraphST, 0.53"],
       ["Annotation", "Linear diffusion, 0.27", "BASS, 0.29", "BANKSY λ = 0.8, 0.32", "SpaGCN, 0.36", "GraphST, 0.30"]]
H = 15.0
fig = plt.figure(figsize=(S.WIDTH, H * S.CM)); fy = lambda cm: 1 - cm / H
rows = [(0, TAB20[:len(nb)], newb, nb, "Breast cancer (10x Visium), block A section 1", 0.7, 5.6),
        (1, TAB20[:len(ns)], news, ns, "Mouse embryo (Stereo-seq), E9.5 E1S1", 8.6, 12.6)]
for r, old, new, nm, title, top, bot in rows:
    gs = fig.add_gridspec(1, 6, left=0.005, right=0.995, top=fy(top + 0.45), bottom=fy(bot), wspace=0.03)
    for c in range(6):
        ax = fig.add_subplot(gs[0, c]); ax.imshow(recolour(*imgs[6 * r + c], old + [GREY_OLD], new + [S.NA]), interpolation="nearest"); ax.axis("off")
        ax.set_title(TIT[r][c], fontsize=7, fontweight="normal", pad=1.5)
    fig.text(0.03, fy(top - 0.55), title, fontsize=8, va="top"); S.letter(fig, 0.003, fy(top - 0.55) + 0.004, "AB"[r])
    lab = [n_.replace("_", " ").replace("Tumor edge", "Tumour edge") for n_ in nm]
    fig.legend(handles=[Patch(color=c) for c in new] + [Patch(color=S.NA)], labels=lab + ["no annotation"], loc="upper center",
               ncol=7, frameon=False, fontsize=7, handlelength=1.2, handleheight=0.8, columnspacing=0.9, handletextpad=0.4,
               bbox_to_anchor=(0.5, fy(bot + 0.05)))
fig.savefig(os.path.join(FIGD, "nar_figS3_maps_v8.pdf")); fig.savefig(os.path.join(FIGD, "nar_figS3_maps_v8.png"))
print("breast classes", len(nb), "stereo tissues", len(ns))
