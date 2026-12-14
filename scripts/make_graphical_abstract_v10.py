"""Manuscript V10: copy of scripts/make_graphical_abstract_v9.py that imports the V10 Figure 1 code (make_fig1_pipeline_v10,
figstyle_v10); its own size (160 x 64 mm) and 12 pt text are unchanged, and the Canvas keeps matplotlib's multi-line layout (even_lines
off). One fix: the three bottom labels now share one baseline ("Different domains" was 0.4 mm low in V9); otherwise as V9.

V9 notes: Graphical abstract of manuscript V9 (GA-1 to GA-3 of the V8 to-do PDF): one 160 x 64 mm panel (5:2), no title, 12 pt Arial, about
a dozen words, no data plots, axes, intervals or numbers (the forest and the Holm count of V8 are gone, GA-1). Icons and maps are those
of Figure 1 (scripts/make_fig1_pipeline_v10.py; GA-2): left, the brain icon with the DLPFC outlined and the annotated DLPFC 151673 map;
middle, the embedding icon with two arrows to the worst and best of 20 random starts of HiSTaR on DLPFC 151669 (archived raster,
recoloured); right, the "own clustering" and "matched clustering" icons and a PuOr up/down arrow pair. Only viridis maps and PuOr
arrows carry colour; the clustering icons are grey (no family colours, GA-3). Not cited in main.tex; uploaded as a separate file (GA-4).
python scripts/make_graphical_abstract_v10.py -> docs/figures/nar_graphical_abstract_v10.pdf|png
"""
import os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..")]
import figstyle_v10 as S
import make_fig1_pipeline_v10 as F

PT = 12                                     # one text size, 12 pt (GA-2: 12 to 16 pt)
GREY_FILL, GREY_LINE = "#D9D9D9", S.INK2


def main():
    S.setup()
    plt.rcParams["image.composite_image"] = False
    W, H = 158.0, 62.0                      # + 1 mm margin on each side = 160 x 64 mm
    cv = F.Canvas(W, H); ax = cv.ax
    arrow = dict(lw=1.5, mutation_scale=11)
    lab = lambda x, y, s, **k: cv.text(x, y, s, size=PT, ha="center", **k)

    yl = 54.0                                # one baseline row for the three bottom labels
    # V10: the three bottom labels are drawn with va="baseline" on the baseline "Spatial domains" gets with va="top" at yl; with va="top"
    # matplotlib 3.11 centres each line's ink, so "Different domains" (no descender) sat 0.4 mm lower than the other two in V9.
    tb = cv.ax.text(0, 0, "Spatial domains", fontsize=PT, va="baseline", linespacing=1.13); ybase = yl - cv.bbox_mm(tb)[1]; tb.remove()
    low = lambda x, s, **k: cv.text(x, ybase, s, size=PT, ha="center", va="baseline", **k)
    # ---------------- left: tissue and its annotated domains
    bw = 24.0
    F.brain_icon(cv, 0.5, 0.5, bw, lw=1.0)
    C, code, names = F.section("dlpfc", "151673")
    F.spot_map(cv, C, code, F.layer_pal(names), 11.0, 23.0, 25.0, 27.5)
    cv.arrow(5.0, 16.5, 10.2, 24.6, **arrow)
    low(23.5, "Spatial domains")

    # ---------------- middle: same embedding, different domains
    xm = 73.0
    cv.arrow(38.5, 37.0, 44.5, 37.0, **arrow)
    lab(xm, 0.5, "Same embedding")
    ew, eh = 40.0, 15.5; ye = 7.5
    F.embedding_icon(cv, xm - ew / 2, ye, ew, eh, lw=1.25, ps=1.0)
    worst, best = F.archived_starts(F.section("dlpfc", "151669")[2])
    mw = 22.0; y_m = 29.5
    b1 = F.raster_map(cv, worst, xm - 2.0 - mw, y_m, mw, mw)
    b2 = F.raster_map(cv, best, xm + 2.0, y_m, mw, mw)
    cv.arrow(xm - 3.0, ye + eh + 0.8, b1[0] + b1[2] / 2 + 2.5, y_m - 0.8, **arrow)
    cv.arrow(xm + 3.0, ye + eh + 0.8, b2[0] + b2[2] / 2 - 2.5, y_m - 0.8, **arrow)
    low(xm, "Different domains")

    # ---------------- right: own vs matched clustering, ranking changes
    cv.arrow(101.5, 37.0, 107.5, 37.0, **arrow)
    s_ = 5.4; gap = 1.4; wr = 3 * s_ + 2 * gap; x0 = 110.0
    for k, (kinds, text) in enumerate(((("ellipse", "square", "hexagon"), "Own\nclustering"), (("ellipse",) * 3, "Matched\nclustering"))):
        yr = 1.5 + k * 14.5                   # top of a two-line label (9.6 mm high)
        for i, kd in enumerate(kinds):
            F.cluster_icon(cv, kd, x0 + s_ / 2 + i * (s_ + gap), yr + 4.8, s_, GREY_LINE, fill_frac=0.18)
        cv.text(x0 + wr + 2.5, yr, text, size=PT)
    xc = x0 + (wr + 2.5 + 20.0) / 2
    F.updown_icon(cv, xc - 8.0, 32.0, 16.0, 16.5)
    low(xc, "Ranking changes", weight="bold")

    bad, sizes = cv.check()
    out = os.path.join(F.FIG, "nar_graphical_abstract_v10")
    S.save(cv.fig, out, max_width_mm=160.0)
    words = sum(len(t.get_text().replace("\n", " ").split()) for t, _, _ in cv.txt)
    print("font sizes:", sizes, " words:", words)
    print("clearance violations:", len(bad)); [print("  ", b) for b in bad]


if __name__ == "__main__":
    main()
