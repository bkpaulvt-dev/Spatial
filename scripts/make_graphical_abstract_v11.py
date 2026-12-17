"""Graphical abstract of manuscript V11: copy of scripts/make_graphical_abstract_v10.py with figstyle_v11 and the V11 Figure 1 icons
(scripts/make_fig1_pipeline_v11.py: brain stem with a rounded end). Same content, size (160 x 64 mm), icons, maps and words as V10.
V11 drawing changes only:
  GA9-1  centred: the content is shifted so the ink has equal margins left and right (V10 2.2 and 9.7 mm) and top and bottom.
  GA9-2  "Ranking changes" in regular weight like the other labels; the three bottom labels keep one baseline.
  GA9-3  text 14 pt (V10 12 pt, the floor of the 12 to 16 pt range), so it stays at 12 pt or more if the abstract is shown at 140 mm.
  GA9-4  every arrow links two elements: it starts 1.5 mm from the ink of its source and its head ends 1.5 mm from the ink of its
         target (measured on the drawn icons and maps), horizontal arrows on the vertical centre of the maps.
Not cited in main.tex; uploaded as the separate graphical-abstract file.
python scripts/make_graphical_abstract_v11.py -> docs/figures/nar_graphical_abstract_v11.pdf|png
"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import figstyle_v11 as S
import make_fig1_pipeline_v11 as F

PT = 14                                     # V11 (GA9-3): one text size, 14 pt
GREY_FILL, GREY_LINE = "#D9D9D9", S.INK2
GAP_A = 1.5                                 # mm of white between an arrow and the ink of its source and target
ARROW = dict(lw=1.5, mutation_scale=11)
TAIL_INK, TIP_INK = 0.26, 0.34              # measured at 1200 dpi: ink of this arrow style before its start / short of its end, mm


def link(cv, p0, p1):
    """Arrow from p0 to p1 (the ink points of source and target), shortened so 1.5 mm of white is left at both ends."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float); u = (p1 - p0) / np.linalg.norm(p1 - p0)
    a = p0 + u * (GAP_A + TAIL_INK); b = p1 - u * (GAP_A - TIP_INK)
    cv.arrow(*a, *b, **ARROW)


def main():
    S.setup()
    plt.rcParams["image.composite_image"] = False
    W, H = 158.0, 62.0                      # + 1 mm margin on each side = 160 x 64 mm
    cv = F.Canvas(W, H); ax = cv.ax
    page = ax.patches[0]                    # the white full-page rectangle of the Canvas
    n0 = len(ax.patches)
    lab = lambda x, y, s, **k: cv.text(x, y, s, size=PT, ha="center", **k)

    yl = 54.5                                # one baseline row for the three bottom labels
    tb = cv.ax.text(0, 0, "Spatial domains", fontsize=PT, va="baseline", linespacing=1.13); ybase = yl - cv.bbox_mm(tb)[1]; tb.remove()
    low = lambda x, s, **k: cv.text(x, ybase, s, size=PT, ha="center", va="baseline", **k)

    # ---------------- left: tissue and its annotated domains (brain above the map, one vertical link)
    xl_c = 21.0; bw = 23.0; mwl, mhl = 26.0, 24.0; yml = 25.0
    k0 = len(ax.patches)
    F.brain_icon(cv, xl_c - bw / 2, 0.5, bw, lw=1.0)
    brain = ax.patches[k0:]
    C, code, names = F.section("dlpfc", "151673")
    P, sc = F.spot_map(cv, C, code, F.layer_pal(names), xl_c - mwl / 2, yml, mwl, mhl)
    d_ = np.median(F.cKDTree(C).query(C, 2)[0][:, 1]) * sc; rs = 0.95 * d_ / 2
    low(xl_c, "Spatial domains")

    # ---------------- middle: same embedding, different domains
    xm = 77.0
    lab(xm, 0.5, "Same embedding")
    ew, eh = 40.0, 14.5; ye = 8.0
    n_emb = len(ax.patches); n_col = len(ax.collections)
    F.embedding_icon(cv, xm - ew / 2, ye, ew, eh, lw=1.25, ps=1.0)
    emb = list(ax.patches[n_emb:]) + list(ax.collections[n_col:])
    worst, best = F.archived_starts(F.section("dlpfc", "151669")[2])
    mw = 22.0; y_m = 29.0
    b1 = F.raster_map(cv, worst, xm - 2.0 - mw, y_m, mw, mw)
    b2 = F.raster_map(cv, best, xm + 2.0, y_m, mw, mw)
    low(xm, "Different domains")

    # ---------------- right: own vs matched clustering, ranking changes
    s_ = 5.4; gap = 1.4; wr = 3 * s_ + 2 * gap
    tws = [cv.bbox_mm(cv.ax.text(0, 0, t_, fontsize=PT)) for t_ in ("clustering", "Matched")]
    for t_ in cv.ax.texts[-2:]: t_.remove()
    wtext = max(b[2] - b[0] for b in tws)
    x0 = W - (wr + 2.5 + wtext) - 0.5
    for k, (kinds, text) in enumerate(((("ellipse", "square", "hexagon"), "Own\nclustering"), (("ellipse",) * 3, "Matched\nclustering"))):
        yr = 1.0 + k * 14.0                   # top of a two-line label
        for i, kd in enumerate(kinds):
            F.cluster_icon(cv, kd, x0 + s_ / 2 + i * (s_ + gap), yr + 5.4, s_, GREY_LINE, fill_frac=0.18)
        cv.text(x0 + wr + 2.5, yr, text, size=PT)
    xc = x0 + (wr + 2.5 + wtext) / 2
    yc_m = b1[1] + b1[3] / 2                  # vertical centre of the middle maps
    hu = 16.5; F.updown_icon(cv, xc - 8.0, yc_m - hu / 2, 16.0, hu)
    low(xc, "Ranking changes")                # V11 (GA9-2): regular weight

    # ---------------- arrows that link elements (GA9-4)
    cv.fig.canvas.draw()
    xa = xl_c - 1.5                                                    # the brain-map link, left of the brain stem
    top_map = P[np.abs(P[:, 0] - xa) < 1.0, 1].min() - rs              # map ink right under the link
    ys_ = []                                                           # brain ink bottom at x = xa (polygon outlines, 1.0 pt line)
    for p_ in brain:
        v = np.asarray(p_.get_path().transformed(p_.get_patch_transform()).vertices); m_ = np.abs(v[:, 0] - xa) < 0.6
        if m_.any(): ys_.append(v[m_, 1].max())
    bot_brain = max(ys_) + 0.5 * 1.0 * 25.4 / 72
    link(cv, (xa, bot_brain), (xa, top_map))
    # left map -> middle maps, on the vertical centre of the middle maps
    rP = P[np.abs(P[:, 1] - yc_m) < 1.0, 0].max() + rs
    link(cv, (rP, yc_m), (b1[0], yc_m))
    # embedding -> each map: from the embedding ink bottom to the map tops (map centres)
    vy = [np.asarray(p_.get_path().transformed(p_.get_patch_transform()).vertices)[:, 1].max() + 1.25 * 25.4 / 72 / 2
          for p_ in emb if hasattr(p_, "get_patch_transform")]                        # ellipse outlines (1.25 pt)
    vy += [np.asarray(c_.get_offsets())[:, 1].max() for c_ in emb if hasattr(c_, "get_offsets")]   # points
    e_bot = max(vy)                                                                    # lowest ink of the embedding icon
    for b, sgn in ((b1, -1), (b2, 1)):
        link(cv, (xm + sgn * 3.0, e_bot), (b[0] + b[2] / 2 - sgn * 2.5, b[1]))
    # middle maps -> ranking arrows
    link(cv, (b2[0] + b2[2], yc_m), (xc - 8.0, yc_m))

    # ---------------- centre the ink on the page (GA9-1): shift the view, keep the white page under it
    cv.fig.canvas.draw()
    dpi = cv.fig.dpi; buf = np.asarray(cv.fig.canvas.buffer_rgba())[..., :3].min(-1)
    cols = np.where((buf < 250).any(0))[0]; rows = np.where((buf < 250).any(1))[0]
    pxmm = 25.4 / dpi
    l_, r_ = cols[0] * pxmm, W - (cols[-1] + 1) * pxmm; t_, b_ = rows[0] * pxmm, H - (rows[-1] + 1) * pxmm
    dx, dy = (r_ - l_) / 2, (b_ - t_) / 2
    ax.set_xlim(-dx, W - dx); ax.set_ylim(H - dy, -dy)
    page.set_xy((-dx, -dy))
    print(f"ink margins before centring: left {l_:.2f} right {r_:.2f} top {t_:.2f} bottom {b_:.2f} mm; shift {dx:.2f}, {dy:.2f} mm")

    bad, sizes = cv.check()
    out = os.path.join(F.FIG, "nar_graphical_abstract_v11")
    S.save(cv.fig, out, max_width_mm=160.0)
    words = sum(len(t.get_text().replace("\n", " ").split()) for t, _, _ in cv.txt)
    print("font sizes:", sizes, " words:", words)
    print("clearance violations:", len(bad)); [print("  ", b) for b in bad]


if __name__ == "__main__":
    main()
