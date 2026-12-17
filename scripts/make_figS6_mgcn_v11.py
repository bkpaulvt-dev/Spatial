"""Supplementary Figure S6 of manuscript V11 (Spatial-MGCN ARI after every training epoch): copy of scripts/make_figS6_mgcn_v10.py with
figstyle_v11. Data, panels, colours and size are those of V10. V11 drawing changes only:
  S9-4  the final-epoch circles are spread sideways (a beeswarm in mm around the final epoch, values unchanged) so no circle hides
        another or a label-selected dot; the x axis runs to 228 epochs to make room (ticks still 0 to 200).
  V10-S1 key "One section", "Label-selected epoch" and "Final epoch" (sentence case, no semicolon; the detail is in the legend).
  V9-G7 y title "ARI (k-means with a fixed seed)" (no comma).
Data: results/mgcn_epochs/*.json (seed-0 rerun; Stereo-seq not part of it). Writes docs/figures/nar_figS_mgcn_v11.pdf/.png.
python scripts/make_figS6_mgcn_v11.py"""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v11 as S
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
XL = (-4.0, 228.0)                                    # V11: room right of epoch 200 for the spread circles (S9-4)
MS_SEL, MS_FIN, MEW = 3.8, 3.6, 0.7                   # marker sizes (pt) and edge width
R_SEL = (MS_SEL + MEW) / 2 * 25.4 / 72                # outer radius in mm
R_FIN = (MS_FIN + MEW) / 2 * 25.4 / 72
CLEAR = 0.15                                          # mm of white between two markers


def spread(xf, ys, fixed, mm_x, mm_y, right_max, step=0.05):
    """Beeswarm around one x: for each final value (in order of y) the smallest sideways shift (mm; at most right_max mm to the right,
    so the circles stay inside the axis) that keeps CLEAR mm from every circle already placed and from every label-selected dot
    (fixed, (x, y) in data units). Returns x positions in data units; the y values are not changed."""
    P = [(fx * mm_x, fy * mm_y, R_SEL) for fx, fy in fixed]; out = np.empty(len(ys))
    cand = sorted(np.arange(-12.0, right_max + 1e-9, step), key=lambda d: (abs(d), d < 0))
    for i in np.argsort(ys):
        cy = ys[i] * mm_y
        for dx in cand:
            cx = xf * mm_x + dx
            if all(np.hypot(cx - px, cy - py) >= R_FIN + pr + CLEAR - 1e-9 for px, py, pr in P):
                break
        else:
            raise RuntimeError("no free place")
        P.append((cx, cy, R_FIN)); out[i] = cx / mm_x
    return out


axs, shifts = [], {}
for k, (ds, name) in enumerate(DSN):
    xl = x0 + k * (w + gap)
    ax = fig.add_axes([xl / W_MM, 1 - (top + h) / H_MM, w / W_MM, h / H_MM]); axs.append(ax)
    g = sorted(G[ds], key=lambda e: e["section"])
    for e in g:
        a = np.asarray(e["epoch_ari"]); ax.plot(np.arange(len(a)), a, color=LINE, lw=0.8, zorder=2)
    mm_x, mm_y = w / (XL[1] - XL[0]), h / (yhi - ylo)
    A = [np.asarray(e["epoch_ari"]) for e in g]
    sel = [(int(np.argmax(a)), float(a.max())) for a in A]
    fin_y = np.array([a[-1] for a in A]); xf = len(A[0]) - 1
    assert all(len(a) == len(A[0]) for a in A)
    fin_x = spread(xf, fin_y, sel, mm_x, mm_y, right_max=(XL[1] - xf) * mm_x - R_FIN - 0.2)
    shifts[name] = (fin_x - xf) * mm_x
    for fx, fy in zip(fin_x, fin_y):
        ax.plot(fx, fy, "o", ms=MS_FIN, mfc="white", mec=S.INK, mew=MEW, zorder=4, clip_on=False)
    for sx, sy in sel:
        ax.plot(sx, sy, "o", ms=MS_SEL, mfc=RED, mec=S.INK, mew=MEW, zorder=5, clip_on=False)
    assert fin_x.max() * mm_x + R_FIN < XL[1] * mm_x, "spread circles run past the axis end"
    ax.set_xlim(*XL); ax.set_ylim(ylo, yhi)
    ax.set_xticks([0, 50, 100, 150, 200]); ax.set_xlabel("Training epoch", labelpad=1.5)
    ax.yaxis.grid(True, color=S.GRID, lw=0.25); ax.set_axisbelow(True)
    if k == 0:
        ax.set_ylabel("ARI ($k$-means with a fixed seed)", labelpad=2)
    else:
        ax.tick_params(axis="y", labelleft=False)
    n = len(g)
    L = 1.0 if k == 0 else xl - 3.0
    S.letter(fig, L, 1.0, "ABCD"[k])
    fig.text((L + 4.5) / W_MM, 1 - 1.25 / H_MM, f"{name} ({n})", fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top")
fig.legend([Line2D([], [], color=LINE, lw=0.8), Line2D([], [], ls="none", marker="o", ms=MS_SEL, mfc=RED, mec=S.INK, mew=MEW),
            Line2D([], [], ls="none", marker="o", ms=MS_FIN, mfc="white", mec=S.INK, mew=MEW)],
           ["One section", "Label-selected epoch", "Final epoch"],
           loc="upper center", bbox_to_anchor=(0.5 * (1.0 + W_MM - 1.0) / W_MM, 1 - (top + h + 9.5) / H_MM), ncol=3, fontsize=S.PT_LABEL,
           handlelength=1.8, handletextpad=0.5, columnspacing=2.5, borderaxespad=0, frameon=False)
fig.canvas.draw()
small = [t.get_text() for t in fig.findobj(plt.Text) if t.get_text().strip() and t.get_fontsize() < S.PT_LABEL]
assert not small, small
OUT = os.path.join(ROOT, "docs", "figures", "nar_figS_mgcn_v11")
S.save(fig, OUT)
for ds, name in DSN:
    g = G[ds]; A = [np.asarray(e["epoch_ari"]) for e in g]
    print(f"{name}: n={len(g)} selected epochs {sorted(int(np.argmax(a)) for a in A)}  mean selected {np.mean([a.max() for a in A]):.3f}  "
          f"mean final {np.mean([a[-1] for a in A]):.3f}  final-circle shifts (mm) {np.round(np.sort(shifts[name]), 2).tolist()}")
