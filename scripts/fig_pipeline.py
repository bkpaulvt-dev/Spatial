"""Figure 1 of manuscript V11 (study design): copy of scripts/make_fig1_pipeline_v10.py with figstyle. Layout, size (172 x 98 mm),
data and text are those of V10 except these drawing changes:
  F1-1    arrows between the cards: centred in the 3.0 mm gutter with 0.5 mm of white to both cards (measured on the ink: V10 had
          0.17 mm at the tail and 0.58 mm at the head).
  V10-F1-1 B: the brain-to-section arrow ends 2.0 mm above the top spot of the grey section (V10 0.9 mm); its tail stays 0.6 mm
          below the brain icon's box.
  F1-6    B: the grey section is drawn with spots 1.6 x the spot pitch (V10 0.9), so the hexagonal gaps no longer print as faint
          white diagonal lines; the zoom box and graph are unchanged.
  F1-7    B (and the graphical abstract, which imports brain_icon): the brain stem is a tapered, slightly curved stem with a rounded
          end instead of a straight rectangle with a flat cut end.
  F1-4, V9-G7  E: the metric line reads "ARI in the main text / NMI AMI and F1 / in the supplement" (no commas; "Supplementary" was
          used as a noun).
  F1-5    E: the paired-differences schematic uses grey half-eyes (half density, thick interval bar, open dot), the plot type of
          Figure 5B, instead of dots with interval lines; same four positions, the grey margin band and centre line kept.
  S9-2    A: the Stereo-seq tissue Sclerotome is orange #E69F00 (as Supplementary Figure S3 V11), not black.
  V10-G2  panel letters at x = 1.0 mm (A) and y = 0.9 mm (all), unchanged from V10 (the reference for the other figures).
The 2 mm clearance check (NG-10) is unchanged. The icon helpers are imported by scripts/graphical_abstract.py.
python scripts/fig_pipeline.py -> docs/figures/fig_pipeline.pdf|png

V10 notes (data): section coordinates and annotations from spatialbench.data.load_section; linear diffusion on DLPFC 151673 seed 0 from
results/v8_fig1_runs (embedding for the icon in D, labels for the prediction map in E); the 20-start strip from
results/clustering_lottery.jsonl (HiSTaR, DLPFC 151669); the worst and best start maps are the archived raster of the v2 figure
(docs/figures/nar_fig1_pipeline_v2.pdf, image 16 with its soft mask 17), recoloured from the v2 domain palette to the viridis layer
palette (the embedding results/emb/dlpfc_151669_histar.npy is not on this server).
"""
import os, sys, json, glob, subprocess, tempfile
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Rectangle, Polygon, FancyBboxPatch, RegularPolygon
from PIL import Image
from scipy.spatial import cKDTree
from scipy.optimize import linear_sum_assignment
from scipy.interpolate import splprep, splev

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle as S

FIG = os.path.join(ROOT, "docs", "figures")
INK, INK2 = S.INK, S.INK2
NODE = "#52514E"                       # graph nodes (F1-N6)
SPOT = "#BDBDBD"                       # unlabelled spots
CARD = S.tint(INK2, 0.06)              # 6% grey card fill (R1-1)
EMB_PT = "#9E9E9E"
LAYER_OF = {"Layer1": 0, "Layer2": 1, "Layer3": 2, "Layer4": 3, "Layer5": 4, "Layer6": 5, "WM": 6}
DOM_V2 = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#6250d6", "#52514e", "#e34948"]   # v2 domain palette (archived raster)
TOLM = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#AA4499"]     # Tol muted: other tissues
TOL12 = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#AA4499", "#882255", "#6699CC", "#AA7744",
         "#E69F00"]                                                                                  # Stereo-seq tissues, as in S3 (V11: Sclerotome orange, S9-2)
BRCA_RAMPS = {"DCIS/LCIS": ["#3F007D", "#6A51A3", "#9E9AC8", "#BCBDDC", "#DADAEB"], "Healthy": ["#006D2C", "#74C476"],
              "IDC": ["#67000D", "#A50F15", "#CB181D", "#EF3B2C", "#FB6A4A", "#FC9272", "#FCBBA1"],
              "Tumor_edge": ["#08306B", "#08519C", "#2171B5", "#4292C6", "#6BAED6", "#9ECAE1"]}            # S3 breast palette (F1-N8)
LW_ICON = 0.75
LH, PL = 3.0, 3.0                      # measured height of one 8 pt line and the line pitch (linespacing 1.13), mm
ARROW = dict(arrowstyle="-|>", mutation_scale=7, lw=1.0, color=INK2, shrinkA=0, shrinkB=0)           # the one arrow style
TAIL_INK, TIP_INK = 0.18, 0.23        # V11: measured at 1200 dpi, the ink of ARROW starts 0.18 mm before its start point and its head
                                      # tip ends 0.23 mm before its end point


# ------------------------------------------------------------------ canvas in mm, y down, with a clearance register
class Canvas:
    def __init__(self, w_mm, h_mm, even_lines=False):
        """even_lines=True (V10, Figure 1 only): multi-line top-aligned labels are drawn one line at a time on fixed baselines.
        matplotlib 3.11 centres each line's ink in its line box, so lines with descenders (GraphST, hypothalamus) pushed the next
        line down by up to 0.6 mm in V9; the graphical abstract keeps the default (False)."""
        self.W, self.H = w_mm, h_mm
        self.fig = plt.figure(figsize=(w_mm * S.MM, h_mm * S.MM))
        self.ax = self.fig.add_axes([0, 0, 1, 1]); self.ax.set_xlim(0, w_mm); self.ax.set_ylim(h_mm, 0); self.ax.axis("off")
        self.ax.add_patch(Rectangle((0, 0), w_mm, h_mm, fc="white", ec="none", zorder=0))   # full page, so the saved size is fixed
        self.txt, self.obs, self.cards = [], [], []
        self.even, self._ml = even_lines, 0

    @staticmethod
    def pitch_mm(size, weight, ls):
        """Baseline pitch matplotlib uses for a fixed linespacing: ls x (OS/2 typo ascender + descender) of the font, in mm."""
        from matplotlib.font_manager import FontProperties, fontManager, get_font
        f = get_font(fontManager._find_fonts_by_props(FontProperties(family="Arial", weight=weight, size=size)))
        o2 = f.get_sfnt_table("OS/2"); upem = f.get_sfnt_table("head")["unitsPerEm"]
        return ls * (o2["sTypoAscender"] - o2["sTypoDescender"]) / upem * size / 72 * 25.4

    def text(self, x, y, s, size=S.PT_LABEL, weight="normal", ha="left", va="top", color=INK, group=None, ls=1.13, inside=False, **kw):
        """inside=True: a label printed inside its own mark (count badge), exempt from the mark clearance."""
        if self.even and "\n" in s and va == "top":
            lines = s.split("\n")
            if group is None:
                self._ml += 1; group = f"_lines{self._ml}"        # lines of one label are not checked against each other
            tb = self.ax.text(x, 0, lines[0], fontsize=size, fontweight=weight, ha=ha, va="baseline", linespacing=ls, **kw)
            base = y - self.bbox_mm(tb)[1]; tb.remove()          # first baseline exactly where va="top" puts it
            P = self.pitch_mm(size, weight, ls); out = []
            for k, line in enumerate(lines):
                t = self.ax.text(x, base + k * P, line, fontsize=size, fontweight=weight, ha=ha, va="baseline", color=color,
                                 linespacing=ls, zorder=20, **kw)
                self.txt.append((t, group, inside)); out.append(t)
            return out[0]
        t = self.ax.text(x, y, s, fontsize=size, fontweight=weight, ha=ha, va=va, color=color, linespacing=ls, zorder=20, **kw)
        self.txt.append((t, group, inside)); return t

    def mark(self, x0, y0, x1, y1, name="mark"):
        self.obs.append(("rect", (min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1)), name))

    def seg(self, x0, y0, x1, y1, name="line"):
        self.obs.append(("seg", (x0, y0, x1, y1), name))

    def arrow(self, x0, y0, x1, y1, **kw):
        st = dict(ARROW); st.update(kw)
        self.ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), zorder=6, **st))
        self.seg(x0, y0, x1, y1, "arrow")

    def card(self, x, y, w, h, fill=CARD):
        self.ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=2", fc=fill, ec="none", zorder=1))
        self.cards.append((x, y, x + w, y + h))

    def bbox_mm(self, t):
        r = self.fig.canvas.get_renderer(); bb = t.get_window_extent(r)
        inv = self.ax.transData.inverted(); (a, b), (c, d) = inv.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
        return min(a, c), min(b, d), max(a, c), max(b, d)

    def check(self, clear=2.0, tol=0.05):
        def rdist(a, b):
            dx = max(0, a[0] - b[2], b[0] - a[2]); dy = max(0, a[1] - b[3], b[1] - a[3]); return np.hypot(dx, dy)

        def sdist(a, s):
            p = np.linspace(0, 1, 80)[:, None] * (np.array(s[2:]) - np.array(s[:2])) + np.array(s[:2])
            dx = np.maximum(0, np.maximum(a[0] - p[:, 0], p[:, 0] - a[2])); dy = np.maximum(0, np.maximum(a[1] - p[:, 1], p[:, 1] - a[3]))
            return float(np.hypot(dx, dy).min())
        B = [(self.bbox_mm(t), g, t.get_text().replace("\n", " / "), ins) for t, g, ins in self.txt]
        lay = [t.get_in_layout() for t, _, _ in self.txt]
        bad = []
        for i in range(len(B)):
            for j in range(i + 1, len(B)):
                if B[i][1] is not None and B[i][1] == B[j][1]: continue
                d = rdist(B[i][0], B[j][0])
                if d < clear - tol: bad.append(f"text-text {d:.2f} mm: '{B[i][2]}' / '{B[j][2]}'")
        for (bb, g, s, ins), in_lay in zip(B, lay):
            for kind, o, nm in self.obs:
                if ins: continue
                d = rdist(bb, o) if kind == "rect" else sdist(bb, o)
                if d < clear - tol: bad.append(f"text-{nm} {d:.2f} mm: '{s}'")
            cx, cy = (bb[0] + bb[2]) / 2, (bb[1] + bb[3]) / 2
            inside = [c for c in self.cards if c[0] <= cx <= c[2] and c[1] <= cy <= c[3]]
            for c in inside:
                m = min(bb[0] - c[0], c[2] - bb[2], bb[1] - c[1], c[3] - bb[3])
                if m < clear - tol: bad.append(f"text-card edge {m:.2f} mm: '{s}'")
            if not inside:
                for c in self.cards:
                    d = rdist(bb, c)
                    if d < clear - tol: bad.append(f"text-card (outside) {d:.2f} mm: '{s}'")
            if (bb[0] < -tol or bb[2] > self.W + tol or bb[1] < -tol or bb[3] > self.H + tol) and in_lay:
                bad.append(f"text off page: '{s}'")
        sizes = sorted({t.get_fontsize() for t, _, _ in self.txt})
        return bad, sizes


# ------------------------------------------------------------------ data helpers
def section(ds, s):
    from spatialbench.data import load_section
    a = load_section(ds, s)
    lab = a.obs["ground_truth"].to_numpy(dtype=object)
    lab = np.array([v if isinstance(v, str) and v not in ("nan", "") else None for v in lab], dtype=object)
    names = sorted({v for v in lab if isinstance(v, str)})
    code = np.array([names.index(v) if isinstance(v, str) else -1 for v in lab])
    return np.asarray(a.obsm["spatial"], float), code, names     # image coordinates, y down (plotted on a y-down page)


def layer_pal(names):
    return [S.LAYERS[LAYER_OF[n]] for n in names]


def brca_pal(names):
    cnt, out = {}, []
    for n in names:
        g = n.rsplit("_", 1)[0]; i = cnt.get(g, 0); cnt[g] = i + 1; out.append(BRCA_RAMPS[g][i])
    return out


def fit_box(C, x, y, w, h):
    """Scale coordinates into the box (x, y, w, h) keeping the aspect ratio, centred; returns points and the scale."""
    c = C - C.min(0); r = c.max(0); sc = min(w / r[0], h / r[1]); c = c * sc
    off = (np.array([w, h]) - c.max(0)) / 2
    return np.c_[x + off[0] + c[:, 0], y + off[1] + c[:, 1]], sc


def spot_map(cv, C, code, pal, x, y, w, h, fill=0.95, na=S.NA, z=4, name="map"):
    P, sc = fit_box(C, x, y, w, h)
    d = np.median(cKDTree(C).query(C, 2)[0][:, 1]) * sc            # spot pitch in mm
    s = (fill * d / 25.4 * 72) ** 2
    col = [pal[k] if k >= 0 else na for k in code] if pal is not None else SPOT
    cv.ax.scatter(P[:, 0], P[:, 1], s=s, c=col, lw=0, rasterized=True, zorder=z)
    r = d / 2
    cv.mark(P[:, 0].min() - r, P[:, 1].min() - r, P[:, 0].max() + r, P[:, 1].max() + r, name)
    return P, sc


def archived_starts(names):
    """Worst and best start maps of HiSTaR on DLPFC 151669: the archived v2 raster split in two, recoloured to the layer palette."""
    tmp = tempfile.mkdtemp(dir=os.environ.get("TMPDIR", os.path.join(ROOT, "..", "tmp")))
    try:
        subprocess.run(["pdfimages", "-png", "-f", "1", "-l", "1", os.path.join(FIG, "nar_fig1_pipeline_v2.pdf"), os.path.join(tmp, "f")], check=True)
        rgb = np.asarray(Image.open(os.path.join(tmp, "f-016.png")).convert("RGB")); al = np.asarray(Image.open(os.path.join(tmp, "f-017.png")))
    finally:
        for f in glob.glob(os.path.join(tmp, "f-*.png")): os.remove(f)
        os.rmdir(tmp)
    hx = lambda h_: np.array([int(h_[i:i + 2], 16) for i in (1, 3, 5)], float)
    old = [DOM_V2[k] for k in range(len(names))] + ["#dddcd6"]; new = layer_pal(names) + [S.NA]
    O = np.stack([hx(c) for c in old]); N = np.stack([hx(c) for c in new])
    k = ((rgb[:, :, None, :].astype(float) - O[None, None]) ** 2).sum(-1).argmin(-1)
    img = np.zeros(rgb.shape[:2] + (4,), np.uint8); img[..., :3] = N[k]; img[..., 3] = al
    cols = np.where((al > 20).sum(0) > 0)[0]; cut = cols[np.where(np.diff(cols) > 1)[0][0]]          # transparent gap between the two maps
    out = []
    for part in (img[:, :cut + 1], img[:, cut + 1:]):
        c_ = np.where((part[..., 3] > 20).sum(0) > 0)[0]; r_ = np.where((part[..., 3] > 20).sum(1) > 0)[0]
        out.append(part[r_.min():r_.max() + 1, c_.min():c_.max() + 1])
    return out                                                       # [worst, best], as placed in the v2 figure


def raster_map(cv, img, x, y, w, h, z=4, name="map"):
    ar = img.shape[1] / img.shape[0]
    ww, hh = (w, w / ar) if w / h < ar else (h * ar, h)
    x0, y0 = x + (w - ww) / 2, y + (h - hh) / 2
    cv.ax.imshow(img, extent=[x0, x0 + ww, y0 + hh, y0], interpolation="nearest", zorder=z)
    cv.mark(x0, y0, x0 + ww, y0 + hh, name)
    return x0, y0, ww, hh


def lottery_aris():
    for l_ in open(os.path.join(ROOT, "results", "clustering_lottery.jsonl")):
        r_ = json.loads(l_)
        if r_["method"] == "histar" and str(r_["slice"]) == "151669" and r_.get("dataset", "dlpfc") == "dlpfc":
            return np.array([f_["ARI"] for f_ in r_["fits"]])
    raise RuntimeError("HiSTaR 151669 not in clustering_lottery.jsonl")


def ld_run():
    return np.load(os.path.join(ROOT, "results", "v8_fig1_runs", "dlpfc__151673__linear_diffusion__s0.npz"))


# ------------------------------------------------------------------ flat icons (drawn here; no third-party icons)
def _smooth(pts, n=300):
    p = np.asarray(pts, float); tck, _ = splprep([np.r_[p[:, 0], p[0, 0]], np.r_[p[:, 1], p[0, 1]]], s=0, per=True)
    return np.column_stack(splev(np.linspace(0, 1, n), tck))


def _ell(cx, cy, w, h, ang=0, n=120):
    t = np.linspace(0, 2 * np.pi, n); a = np.radians(ang)
    x, y = w / 2 * np.cos(t), h / 2 * np.sin(t)
    return np.c_[cx + x * np.cos(a) - y * np.sin(a), cy + x * np.sin(a) + y * np.cos(a)]


def brain_icon(cv, x, y, w, fill="#E3E3E3", line=INK2, dlpfc=True, lw=LW_ICON, z=5, pad=0.5):
    """Flat lateral view of a human brain (frontal lobe left) in the box (x, y, w, 0.8 w), 0.5 mm padding; DLPFC outlined."""
    h = 0.8 * w; iw, ih = w - 2 * pad, h - 2 * pad
    f = lambda P: np.c_[x + pad + P[:, 0] * iw, y + pad + (0.80 - P[:, 1]) / 0.80 * ih]        # unit icon (y up, 0..0.8) -> mm
    cer = _smooth([(0.02, 0.42), (0.06, 0.58), (0.16, 0.69), (0.30, 0.76), (0.46, 0.78), (0.62, 0.76), (0.76, 0.70), (0.88, 0.60),
                   (0.96, 0.47), (0.97, 0.35), (0.90, 0.28), (0.78, 0.26), (0.66, 0.25), (0.56, 0.21), (0.44, 0.16), (0.32, 0.16),
                   (0.24, 0.22), (0.20, 0.29), (0.12, 0.28), (0.05, 0.33)])
    stem = _smooth([(0.565, 0.25), (0.685, 0.245), (0.705, 0.17), (0.698, 0.10), (0.683, 0.045), (0.662, 0.012), (0.633, 0.006),
                    (0.610, 0.026), (0.600, 0.075), (0.583, 0.125), (0.568, 0.185)])   # V11 (F1-7): tapered, curved, rounded end
    cbl = _ell(0.80, 0.20, 0.30, 0.18, -8)
    for P, zz in ((stem, z), (cbl, z + 0.1), (cer, z + 0.2)):
        cv.ax.add_patch(Polygon(f(P), closed=True, fc=fill, ec=line, lw=lw, zorder=zz, joinstyle="round"))
    for k in (0.17, 0.21, 0.25):                                       # cerebellar folia
        q = _ell(0.80, k + 0.0, 0.26, 0.02, -8, 60)[30:]
        cv.ax.plot(*f(q).T, color=line, lw=0.4, zorder=z + 0.15, solid_capstyle="round")
    sulci = [[(0.22, 0.30), (0.38, 0.36), (0.55, 0.40), (0.64, 0.47)], [(0.52, 0.775), (0.50, 0.64), (0.47, 0.55), (0.44, 0.45)],
             [(0.12, 0.58), (0.24, 0.63), (0.38, 0.64)], [(0.09, 0.45), (0.21, 0.48), (0.33, 0.47)], [(0.62, 0.71), (0.66, 0.59), (0.78, 0.53)],
             [(0.32, 0.24), (0.46, 0.29), (0.60, 0.32)], [(0.80, 0.62), (0.86, 0.48), (0.92, 0.40)]]
    for sp in sulci:
        p = np.asarray(sp); tck, _ = splprep([p[:, 0], p[:, 1]], s=0, k=min(3, len(p) - 1)); q = np.column_stack(splev(np.linspace(0, 1, 60), tck))
        cv.ax.plot(*f(q).T, color=line, lw=0.4, zorder=z + 0.3, solid_capstyle="round")
    if dlpfc:
        d = f(_ell(0.22, 0.555, 0.21, 0.12, 12))
        cv.ax.add_patch(Polygon(d, closed=True, fc=S.tint(S.LAYERS[0], 0.6), ec=line, lw=0.75, zorder=z + 0.4))
    cv.mark(x, y, x + w, y + h, "icon")
    return f(np.array([[0.22, 0.555]]))[0]                              # DLPFC centre in mm


def dice_icon(cv, x, y, s, z=5):
    """Two flat dice (white, 0.75 pt #333333 outline, dark pips) in a box about 1.45 s wide and 1.2 s high."""
    pips = {1: [(0.5, 0.5)], 3: [(0.25, 0.25), (0.5, 0.5), (0.75, 0.75)], 5: [(0.25, 0.25), (0.75, 0.25), (0.5, 0.5), (0.25, 0.75), (0.75, 0.75)]}
    for (ox, oy, n, zz) in ((0, 0.2 * s, 5, z), (0.45 * s, 0, 3, z + 0.2)):
        cv.ax.add_patch(FancyBboxPatch((x + ox, y + oy), s, s, boxstyle=f"round,pad=0,rounding_size={0.18 * s}", fc="white", ec=INK2, lw=LW_ICON, zorder=zz))
        for px, py in pips[n]:
            cv.ax.add_patch(Circle((x + ox + px * s, y + oy + py * s), 0.085 * s, fc=INK2, ec="none", zorder=zz + 0.1))
    cv.mark(x, y, x + 1.45 * s, y + 1.2 * s, "icon")


def cluster_icon(cv, kind, cx, cy, s, col, z=5, fill_frac=0.35):
    """One flat cluster glyph of size s centred at (cx, cy): 'ellipse', 'square' or 'hexagon'; fill = tint of col, outline col."""
    fc, ec = S.tint(col, fill_frac), col
    if kind == "ellipse":
        p = Polygon(_ell(cx, cy, s, 0.62 * s, -25), closed=True, fc=fc, ec=ec, lw=LW_ICON, zorder=z)
    elif kind == "square":
        p = FancyBboxPatch((cx - 0.36 * s, cy - 0.36 * s), 0.72 * s, 0.72 * s, boxstyle=f"round,pad=0,rounding_size={0.12 * s}", fc=fc, ec=ec, lw=LW_ICON, zorder=z)
    else:
        p = RegularPolygon((cx, cy), 6, radius=0.45 * s, orientation=np.pi / 6, fc=fc, ec=ec, lw=LW_ICON, zorder=z)
    cv.ax.add_patch(p)
    cv.mark(cx - s / 2, cy - 0.45 * s, cx + s / 2, cy + 0.45 * s, "icon")


def clustering_row(cv, x, y, s, kinds, cols, gap=1.2, z=5):
    """Three cluster glyphs in a row from (x, y) (top-left); returns the row width."""
    for i, (k, c) in enumerate(zip(kinds, cols)):
        cluster_icon(cv, k, x + s / 2 + i * (s + gap), y + 0.45 * s, s, c, z=z)
    return 3 * s + 2 * gap


def embedding_icon(cv, x, y, w, h, n=800, k=7, sd=1.5, seed=0, pt=EMB_PT, z=4, lw=1.0, ps=0.35):
    """Real embedding (linear diffusion, DLPFC 151673; t-SNE view of 800 spots) as grey points with the 1.5-sd ellipses of a
    7-component Gaussian mixture, each ellipse in the viridis colour of the annotated layer most of its spots belong to.
    The view is stretched to fill the box (axes of a t-SNE view have no units)."""
    from sklearn.decomposition import PCA
    from sklearn.manifold import TSNE
    from sklearn.mixture import GaussianMixture
    E = ld_run()["emb"].astype(float); _, code, names = section("dlpfc", "151673"); pal = layer_pal(names)
    idx = np.random.default_rng(seed).choice(len(E), n, replace=False); cd = code[idx]
    Z = TSNE(2, perplexity=50, random_state=0, init="pca").fit_transform(PCA(20, random_state=0).fit_transform(E)[idx])
    Z = (Z - Z.mean(0)) / Z.std(0); Z[:, 1] = -Z[:, 1]
    gm = GaussianMixture(k, covariance_type="full", random_state=2, n_init=3).fit(Z); lab = gm.predict(Z)
    ells = []
    for kk in range(k):
        ev, V = np.linalg.eigh(gm.covariances_[kk]); ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
        maj = np.bincount(cd[(lab == kk) & (cd >= 0)], minlength=len(names)).argmax()
        ells.append((_ell(*gm.means_[kk], 2 * sd * np.sqrt(ev[1]), 2 * sd * np.sqrt(ev[0]), ang), pal[maj]))
    allp = np.vstack([Z] + [e for e, _ in ells]); lo, hi = allp.min(0), allp.max(0)
    m = lw / 72 * 25.4
    sc = np.array([(w - m) / (hi[0] - lo[0]), (h - m) / (hi[1] - lo[1])]); T_ = lambda Q: (Q - lo) * sc + np.array([x, y]) + m / 2
    cv.ax.scatter(*T_(Z).T, s=ps, c=pt, lw=0, rasterized=True, zorder=z)
    for e, c in ells:
        cv.ax.add_patch(Polygon(T_(e), closed=True, fc="none", ec=c, lw=lw, zorder=z + 1))
    cv.mark(x, y, x + w, y + h, "icon")


def updown_icon(cv, x, y, w, h, z=5):
    """PuOr pair: a purple up arrow and a brown down arrow side by side in the box (x, y, w, h)."""
    bw = (w - 0.25 * w) / 2
    for i, (col, up) in enumerate(((S.UP, True), (S.DOWN, False))):
        x0 = x + i * (bw + 0.25 * w); sh = 0.36 * bw; hh = 0.42 * h
        if up:
            P = [(x0 + bw / 2, y), (x0 + bw, y + hh), (x0 + bw / 2 + sh / 2, y + hh), (x0 + bw / 2 + sh / 2, y + h),
                 (x0 + bw / 2 - sh / 2, y + h), (x0 + bw / 2 - sh / 2, y + hh), (x0, y + hh)]
        else:
            P = [(x0 + bw / 2, y + h), (x0 + bw, y + h - hh), (x0 + bw / 2 + sh / 2, y + h - hh), (x0 + bw / 2 + sh / 2, y),
                 (x0 + bw / 2 - sh / 2, y), (x0 + bw / 2 - sh / 2, y + h - hh), (x0, y + h - hh)]
        cv.ax.add_patch(Polygon(P, closed=True, fc=col, ec="none", zorder=z))
    cv.mark(x, y, x + w, y + h, "icon")


def letter_baseline(cv, s):
    """Baseline (mm from the top) of a panel letter placed by S.letter with its top at 0, so titles share its baseline."""
    t = cv.ax.text(0, 50, s, fontsize=S.PT_LETTER, fontweight="bold", va="baseline"); bb = cv.bbox_mm(t); t.remove()
    return 50 - bb[1]


# ------------------------------------------------------------------ the figure
def main():
    S.setup()
    plt.rcParams["image.composite_image"] = False   # draw each raster map on its own: composited images inside a merged rasterized block are misplaced in the PDF
    GAP = 3.0; NC = 5; WP = 170.0; CW = (WP - (NC - 1) * GAP) / NC; YT = 6.0; HC = 90.0; PAD = 2.0
    X = [i * (CW + GAP) for i in range(NC)]
    cv = Canvas(WP, YT + HC, even_lines=True); ax = cv.ax
    for x, l_, t in zip(X, "ABCDE", ["Datasets", "Spots and graph", "Methods", "Clustering", "Evaluation"]):
        S.letter(cv.fig, x, 0, l_); cv.txt.append((cv.fig.texts[-1], None, False))
        tt = cv.text(x + 4.5, letter_baseline(cv, l_), t, size=S.PT_TITLE, weight="bold", va="baseline")
        tt.set_in_layout(False)      # its layout box reaches 0.4 mm above the ink; the ink stays below the letter's top
    ym = YT + HC / 2
    for i in range(NC - 1):                       # V11 (F1-1): 0.5 mm of white between the arrow ink and each card
        cv.arrow(X[i] + CW + 0.5 + TAIL_INK, ym, X[i + 1] - 0.5 + TIP_INK, ym)

    # ---------------- A: one card per dataset
    na_ = 5; ha_ = (HC - (na_ - 1) * 2.0) / na_; MW = 7.6
    rows = [("dlpfc", "151673", "layer", "10x Visium\nHuman\nDLPFC\n12 sections"),
            ("starmap", "20180417_BZ5_control", "tol", "STARmap\nMouse mPFC\n3 sections"),
            ("merfish", "-0.14", "tol", "MERFISH\nMouse\nhypothalamus\n5 sections"),
            ("brca", "block_a_1", "brca", "10x Visium\nBreast cancer\n1 section"),
            ("stereo", "E9.5_E1S1", "tol12", "Stereo-seq\nMouse\nembryo\n3 sections")]
    for i, (ds, sec, pk, lab) in enumerate(rows):
        y0 = YT + i * (ha_ + 2.0); cv.card(X[0], y0, CW, ha_)
        C, code, names = section(ds, sec)
        pal = {"layer": lambda: layer_pal(names), "tol": lambda: TOLM, "tol12": lambda: TOL12, "brca": lambda: brca_pal(names)}[pk]()
        spot_map(cv, C, code, pal, X[0] + PAD, y0 + PAD - 0.4, MW, ha_ - 2 * PAD + 0.8, fill={"starmap": 1.5, "merfish": 1.5}.get(ds, 0.95))
        first, rest = lab.split("\n", 1)
        tx = X[0] + PAD + MW + 2.2; nl = lab.count("\n") + 1; pitch = PL; hb = (nl - 1) * pitch + LH
        ty = y0 + ha_ / 2 - hb / 2
        cv.text(tx, ty, first, weight="bold", group=f"A{i}")
        cv.text(tx, ty + pitch, rest, group=f"A{i}")

    # ---------------- B: spots and graph (one example section, DLPFC 151673)
    xb, ib = X[1], X[1] + PAD; cb = X[1] + CW / 2; cv.card(xb, YT, CW, HC)
    C, code, names = section("dlpfc", "151673")
    bw = 21.0; sh = 13.0; gr = 10.5; zg = 4.0; sq = 3.0
    hB = [0.8 * bw + 5.2 + sh + zg + 2 * gr + 2.0 + LH, 6.0, LH + 2.0 + sq]
    gB = (HC - 2 * PAD - sum(hB)) / (len(hB) - 1); yB = np.r_[0, np.cumsum(np.array(hB[:-1]) + gB)] + YT + PAD
    y = yB[0]; brain_icon(cv, cb - bw / 2, y, bw)
    y_s = y + 0.8 * bw + 5.2
    GAP_B = 1.0                                    # white between the arrow and the brain, and between the arrow and the section (mm)
    FILL_B = 1.6                                   # V11 (F1-6): spots overlap enough that no antialiased seam shows (hexagonal cover needs > 1.155)
    P, sc = spot_map(cv, C, None, None, cb - 7.0, y_s, 14.0, sh, fill=FILL_B)
    d_b = np.median(cKDTree(C).query(C, 2)[0][:, 1]) * sc                    # spot pitch, mm
    near = np.abs(P[:, 0] - cb) < 1.0
    top_b = P[near, 1].min() - FILL_B * d_b / 2                              # top of the grey section ink under the arrow
    cv.arrow(cb, y + 0.8 * bw + GAP_B + TAIL_INK, cb, top_b - GAP_B + TIP_INK)   # the same white above the tail (to the brain stem) and below the tip
    print("B arrow: %.1f mm of white to the brain and to the section" % GAP_B)
    cen = np.median(C, 0); d = np.linalg.norm(C - cen, axis=1); sel = np.argsort(d)[:30]
    Pz = P[sel]; zx0, zy0 = Pz.min(0) - 0.25; zx1, zy1 = Pz.max(0) + 0.25
    ax.add_patch(Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0, fc="none", ec=INK2, lw=0.75, zorder=6))
    gy = y_s + sh + zg + gr
    ax.add_patch(Circle((cb, gy), gr, fc="white", ec=INK2, lw=0.75, zorder=3)); cv.mark(cb - gr, gy - gr, cb + gr, gy + gr, "graph")
    for sx_, ex_ in ((zx0, cb - gr * 0.82), (zx1, cb + gr * 0.82)):
        ax.plot([sx_, ex_], [zy1, gy - gr * 0.57], color="#9E9E9E", lw=0.5, zorder=2)
    Q = C[sel] - C[sel].mean(0); Q = Q / np.abs(Q).max() * (gr * 0.74) + [cb, gy]
    _, nn = cKDTree(Q).query(Q, 7)
    hub = int(np.argmin(np.linalg.norm(Q - [cb, gy], axis=1)))
    for i in range(len(Q)):
        for j in nn[i, 1:]:
            ax.plot(Q[[i, j], 0], Q[[i, j], 1], color="#C8C8C8", lw=0.35, zorder=4)
    for j in nn[hub, 1:]:
        ax.plot(Q[[hub, j], 0], Q[[hub, j], 1], color=INK2, lw=0.75, zorder=4.5)
    ax.scatter(Q[:, 0], Q[:, 1], s=7, c=NODE, ec="white", lw=0.3, zorder=5)
    cv.text(cb, gy + gr + 2.0, "6-NN graph", ha="center")
    # expression profile of a spot: navy tints (F1-N6)
    y_e = yB[1] + 0.25; ex0 = ib + 1.0
    ax.add_patch(Circle((ex0 + 0.9, y_e + 4.6), 0.9, fc=NODE, ec="none", zorder=5))
    hts = [0.55, 1.0, 0.35, 0.8, 0.5]; tints = [1.0, 0.8, 0.6, 0.45, 0.3]
    for k_, (h_, t_) in enumerate(zip(hts, tints)):
        ax.add_patch(Rectangle((ex0 + 2.6 + k_ * 1.15, y_e + 5.5 - h_ * 5.5), 0.85, h_ * 5.5, fc=S.tint(S.FREE, t_), ec="none", zorder=5))
    ax.plot([ex0 + 2.3, ex0 + 2.6 + 5 * 1.15], [y_e + 5.5] * 2, color=INK2, lw=0.5, zorder=5)
    cv.mark(ex0, y_e, ex0 + 2.6 + 5 * 1.15, y_e + 5.5, "icon")
    cv.text(ex0 + 2.6 + 5 * 1.15 + 2.0, yB[1], "Expression\nprofiles")
    # annotated K (squares in the layer palette), right above the squares (F1-N9)
    gq = 0.6; nK = 7; wq = nK * sq + (nK - 1) * gq; y_q = yB[2] + LH + 2.0
    cv.text(cb, yB[2], "Annotated K given", ha="center")
    for k_ in range(nK):
        ax.add_patch(FancyBboxPatch((cb - wq / 2 + k_ * (sq + gq), y_q), sq, sq, boxstyle="round,pad=0,rounding_size=0.4", fc=S.LAYERS[k_], ec="none", zorder=5))
    cv.mark(cb - wq / 2, y_q, cb + wq / 2, y_q + sq, "icon")
    print("B gap %.2f mm" % gB)

    # ---------------- C: one card per method family, count badge, one name per line
    fams = [(S.DEEP, "Deep graph\nencoders", ["HiSTaR", "GraphST", "STAGATE", "SEDR", "SpaceFlow", "CCST", "Spatial-MGCN", "DeepST", "SpaGCN†"]),
            (S.STAT, "Statistical and\nneighbourhood", ["BANKSY", "NichePCA", "BASS†", "BayesSpace†"]),
            (S.FREE, "Training-free\nbaselines", ["Linear diffusion", "AnisoST", "PCA"])]
    pitch = PL; h2 = pitch + LH; g = 1.6
    hs = [2 * PAD + h2 + g + (len(m) - 1) * pitch + LH for _, _, m in fams]
    extra = (HC - 2 * 2.0 - sum(hs)) / 3; y0 = YT
    for (col, ttl, meths), hh in zip(fams, hs):
        hh += extra; cv.card(X[2], y0, CW, hh)
        ty = y0 + PAD + extra / 2; bd = 4.4
        ax.add_patch(Circle((X[2] + PAD + bd / 2, ty + h2 / 2), bd / 2, fc=col, ec="none", zorder=5))
        cv.text(X[2] + PAD + bd / 2, ty + h2 / 2, str(len(meths)), weight="bold", ha="center", va="center_baseline",
                color=S.text_on(matplotlib.colors.to_rgba(col)), group=f"C{col}", inside=True)
        cv.mark(X[2] + PAD, ty + h2 / 2 - bd / 2, X[2] + PAD + bd, ty + h2 / 2 + bd / 2, "badge")
        xt = X[2] + PAD + bd + 2.0
        cv.text(xt, ty, ttl, weight="bold", group=f"C{col}")
        cv.text(xt, ty + h2 + g, "\n".join(meths), color=INK2, group=f"C{col}")
        y0 += hh + 2.0

    # ---------------- D: same embedding, 20 random starts, worst and best map (the visual centre)
    xd, idl, idr = X[3], X[3] + PAD, X[3] + CW - PAD; cd = X[3] + CW / 2; cv.card(xd, YT, CW, HC)
    aris = lottery_aris()
    sx0, sx1 = idl + 1.4, idr - 1.4; sxv = lambda v: sx0 + v * (sx1 - sx0)
    r_d = 0.5; xs = sxv(aris); ys = np.zeros(len(xs)); placed = []
    for i in np.argsort(xs):                                           # greedy beeswarm around a centre line (F1-N10)
        for k_ in range(40):
            cand = (k_ + 1) // 2 * (1 if k_ % 2 else -1) * 0.5 * r_d
            if all((xs[i] - xs[j]) ** 2 + (cand - ys[j]) ** 2 >= (2 * r_d + 0.12) ** 2 for j in placed):
                ys[i] = cand; break
        placed.append(i)
    span = ys.max() - ys.min() + 2 * r_d
    mw = (CW - 2 * PAD - 1.6) / 2; eh = 13.0; ds_ = 3.0
    hD = [eh + 2.0 + LH, 1.2 * ds_ + 2.2 + span + 1.0 + 2.0 + LH + 2.0 + LH, mw + 2.0 + LH, 2 * (PL + LH) + 2.6 + 0.3]   # V10: +0.3, the "g" of the last line (even_lines)
    gD = (HC - 2 * PAD - sum(hD)) / (len(hD) - 1); yD = np.r_[0, np.cumsum(np.array(hD[:-1]) + gD)] + YT + PAD
    # 1. one embedding
    y = yD[0]; embedding_icon(cv, idl + 0.5, y, CW - 2 * PAD - 1.0, eh)
    cv.text(cd, y + eh + 2.0, "Same embedding", ha="center")
    # 2. 20 random starts on a 0..1 axis, ticks up, "ARI" under the axis centre (F1-6, F1-N10, F1-13: dice)
    y = yD[1]; t_ = cv.text(0, 0, "20 random starts"); tw_ = cv.bbox_mm(t_); t_.remove(); cv.txt.pop()
    wrow = 1.45 * ds_ + 2.0 + (tw_[2] - tw_[0]); x_ = cd - wrow / 2
    dice_icon(cv, x_, y, ds_)
    cv.text(x_ + 1.45 * ds_ + 2.0, y + 0.6 * ds_, "20 random starts", va="center")
    y += 1.2 * ds_ + 2.2; yc = y + r_d - (ys.min())
    lo_i, hi_i = int(np.argmin(aris)), int(np.argmax(aris))
    for i in range(len(xs)):
        ax.add_patch(Circle((xs[i], yc + ys[i]), r_d, fc=S.DEEP, ec="white", lw=0.3, zorder=6))
    for i in (lo_i, hi_i):
        ax.add_patch(Circle((xs[i], yc + ys[i]), r_d + 0.25, fc="none", ec=INK, lw=0.75, zorder=7))
    cv.mark(sx0 - 0.8, y - 0.25, sx1 + 0.8, y + span + 0.25, "dots")
    ya = y + span + 1.0
    ax.plot([sx0, sx1], [ya, ya], color=INK, lw=0.5, zorder=5, solid_capstyle="butt")
    for v_, l_ in ((0, "0"), (0.5, "0.5"), (1, "1")):
        ax.plot([sxv(v_)] * 2, [ya, ya - 0.8], color=INK, lw=0.5, zorder=5)
        cv.text(sxv(v_), ya + 2.0, l_, ha="center")
    cv.mark(sx0, ya - 0.8, sx1, ya, "axis")
    cv.text((sx0 + sx1) / 2, ya + 2.0 + LH + 2.0, "ARI", ha="center")
    # 3. worst and best start: same embedding, different domains
    y = yD[2]; worst, best = archived_starts(section("dlpfc", "151669")[2])
    b1 = raster_map(cv, worst, idl, y, mw, mw); b2 = raster_map(cv, best, idr - mw, y, mw, mw)
    yl = max(b1[1] + b1[3], b2[1] + b2[3]) + 2.0
    cv.text(b1[0] + b1[2] / 2, yl, f"ARI {aris.min():.2f}", ha="center")
    cv.text(b2[0] + b2[2] / 2, yl, f"ARI {aris.max():.2f}", ha="center")
    # 4. own vs matched clustering (F1-N12): three different glyphs vs one ellipse glyph repeated, in the three method colours
    y = yD[3]; s_ = 3.6; cols3 = [S.DEEP, S.STAT, S.FREE]
    for k_, (kinds, lab) in enumerate(((("ellipse", "square", "hexagon"), "Own\nclustering"), (("ellipse",) * 3, "Matched\nclustering"))):
        yy = y + k_ * ((PL + LH) + 2.6)
        wrow = clustering_row(cv, idl + 0.3, yy + ((PL + LH) - 0.9 * s_) / 2, s_, kinds, cols3)
        cv.text(idl + 0.3 + wrow + 2.0, yy, lab)

    # ---------------- E: evaluation
    xe, iel, ier = X[4], X[4] + PAD, X[4] + CW - PAD; ce = X[4] + CW / 2; cv.card(xe, YT, CW, HC)
    Ct, ct, nm_t = section("dlpfc", "151673"); pred = ld_run()["labels"]
    keep = ct >= 0; K = len(nm_t); pu = np.unique(pred[keep]); Mx = np.zeros((len(pu), K))
    for i, c_ in enumerate(pu):
        for k_ in range(K): Mx[i, k_] = np.sum((pred == c_) & (ct == k_))
    r_, c2 = linear_sum_assignment(-Mx); mp = {pu[i]: c2[j] for j, i in enumerate(r_)}
    pm = np.array([mp.get(v, -1) for v in pred])
    mwe, mhe, TH, FH = 10.2, 13.0, 15.0, 13.0
    hE = [mhe + 2.0 + LH, 2 * PL + LH, PL + LH + 2.4 + TH + 2.0 + LH, FH + 2.0 + LH]
    gE = (HC - 2 * PAD - sum(hE)) / (len(hE) - 1); yE = np.r_[0, np.cumsum(np.array(hE[:-1]) + gE)] + YT + PAD
    # 1. annotation vs prediction (linear diffusion, seed 0, clusters matched to layers)
    y = yE[0]
    spot_map(cv, Ct, ct, layer_pal(nm_t), iel, y, mwe, mhe)
    spot_map(cv, Ct, np.where(keep, pm, -1), layer_pal(nm_t), ier - mwe, y, mwe, mhe)
    cv.text(ce, y + mhe / 2, "vs", ha="center", va="center")
    cv.text(iel, y + mhe + 2.0, "Annotation"); cv.text(ier, y + mhe + 2.0, "Prediction", ha="right")
    # 2. metrics
    cv.text(ce, yE[1], "ARI in the main text\nNMI AMI and F1\nin the supplement", ha="center")          # V11 (F1-4, V9-G7)
    # 3. bootstrap over 7 groups: 3 DLPFC donors (4 sections each) and 4 datasets (STARmap 3, MERFISH 5, breast cancer 1, Stereo-seq 3)
    y = yE[2]; cv.text(ce, y, "Bootstrap over\n7 groups", ha="center")
    y += PL + LH + 2.4
    leaves = [4, 4, 4, 3, 5, 1, 3]; gx = np.linspace(iel + 2.0, ier - 2.0, 7); ry, gy_, ly = y + 1.0, y + TH * 0.5, y + TH - 0.3
    ax.add_patch(Circle((ce, ry), 1.0, fc=INK2, ec="none", zorder=5))
    for xx, nl in zip(gx, leaves):
        ax.plot([ce, xx], [ry, gy_], color="#9E9E9E", lw=0.5, zorder=4)
        ax.add_patch(Circle((xx, gy_), 0.7, fc=NODE, ec="none", zorder=5))
        for dx in (np.linspace(-0.6 * (nl - 1) / 2, 0.6 * (nl - 1) / 2, nl) if nl > 1 else [0.0]):
            ax.plot([xx, xx + dx], [gy_, ly], color="#9E9E9E", lw=0.4, zorder=4)
            ax.add_patch(Circle((xx + dx, ly), 0.27, fc="#9E9E9E", ec="none", zorder=5))
    cv.mark(iel, y, ier, y + TH, "tree")
    cv.text((gx[0] + gx[2]) / 2, y + TH + 2.0, "Donors", ha="center"); cv.text((gx[3] + gx[6]) / 2, y + TH + 2.0, "Datasets", ha="center")
    # 4. paired differences with an equivalence margin, drawn in grey (F1-3) as half-eyes like Figure 5B (V11, F1-5): half density
    #    above a thin baseline, the interval as a thick bar on it and the estimate as an open dot
    fy0 = yE[3]; fx = lambda v: iel + 1.5 + v * (CW - 2 * PAD - 3.0)
    ax.add_patch(Rectangle((fx(0.40), fy0), fx(0.60) - fx(0.40), FH, fc=S.GRID, ec="none", zorder=3))
    ax.plot([fx(0.5)] * 2, [fy0, fy0 + FH], color="#9E9E9E", lw=0.5, zorder=3.5)
    HE, RD = 2.3, 0.55                              # half-eye height and dot radius, mm
    for i, (c0, c1, m) in enumerate(((0.04, 0.34, 0.19), (0.22, 0.56, 0.40), (0.36, 0.70, 0.53), (0.62, 0.96, 0.79))):
        yy = fy0 + HE + 0.3 + i * (FH - HE - 0.3 - RD - 0.2) / 3          # baseline of row i
        sd = (c1 - c0) / 3.92; u = np.linspace(max(0.0, m - 3 * sd), min(1.0, m + 3 * sd), 120)
        dens = np.exp(-0.5 * ((u - m) / sd) ** 2)
        poly = np.r_[np.c_[fx(u), yy - HE * dens], [[fx(u[-1]), yy], [fx(u[0]), yy]]]
        ax.add_patch(Polygon(poly, closed=True, fc=S.tint(INK2, 0.22), ec=S.tint(INK2, 0.6), lw=0.5, zorder=4))
        ax.plot([fx(0), fx(1)], [yy, yy], color=S.tint(INK2, 0.45), lw=0.5, zorder=4.1)
        ax.plot([fx(c0), fx(c1)], [yy, yy], color=INK2, lw=2.0, solid_capstyle="butt", zorder=4.2)
        ax.add_patch(Circle((fx(m), yy), RD, fc="white", ec=INK2, lw=0.75, zorder=5))
    cv.mark(fx(0), fy0, fx(1), fy0 + FH, "forest")
    cv.text(ce, fy0 + FH + 2.0, "Paired differences", ha="center")
    print("D gap %.2f mm, E gap %.2f mm" % (gD, gE))

    bad, sizes = cv.check()
    out = os.path.join(FIG, "fig_pipeline")
    S.save(cv.fig, out)
    words = sum(len(t.get_text().replace("\n", " ").split()) for t, _, _ in cv.txt)
    print("font sizes:", sizes, " words:", words, " strip:", aris.min().round(3), aris.max().round(3))
    print("clearance violations:", len(bad)); [print("  ", b) for b in bad]


if __name__ == "__main__":
    main()
