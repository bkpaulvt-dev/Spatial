"""Manuscript V11: copy of scripts/make_fig_simulation_v10.py (Figure 7 of V10, a supplementary figure in V11; layout and letters A-E
kept) with the label fixes of the one-week plan; data and numbers unchanged. Writes docs/figures/nar_figS_simulation_v11.pdf/.png.
- F7-2: y limit of A and B 1.03 (V10 1.0), so the markers at 0.99-1.0 are not cut; ticks unchanged (0.2 to 1.0).
- F7-3 / V9-G7: no commas in titles and labels: D "Seven slower methods in one tissue"; E "Bands (m = 1)", "Blocks (w = 3)", ...;
  axis and column-group labels "Band repeats (m)", "Block side (w)", "Block side in spots (w)".
- V10-G2: first-column letters (A, D) at x = 1.0 mm as in V10; the first-row letters stay under the method key (layout kept).

V10 notes: Manuscript V10 (file fig6, Figure 7 in the text): copy of scripts/make_fig_simulation_v9.py rebuilt at 172 mm wide (figstyle_v10;
co-author, 11 Dec: 172 mm, text at true 8 pt, natural size); content spans x = 1 to 171 mm. Layout changes only, data unchanged:
A and B 44 mm wide (V9 47) at x = 12 and 60; C 47.5 mm wide (V9 53) at x = 123.5, its letter 14 mm left of it as in V9;
D cells 7.6 mm wide (V9 8.0); E maps 20 mm with 7 mm gaps (V9 9) at x = 124; letters B, C, E moved with their panels.
Key of C: "Above zero" / "Below zero" (V9 "Higher" / "Lower"): the dots are coloured by the sign of each tissue's difference; the
longer labels reached within 2 mm of the w = 3 dots, so the key moved up (lower left at -0.50, V9 -0.66). Colour bar label pad 4 pt (V9 2).

V9 notes: Figure 6 of manuscript V9 (simulation of domain size), redrawn per the V8 to-do PDF: style spec (Arial, 8/9/10 pt, built at 185 mm,
1 mm margins via figstyle_v9.save); panel C replaced by a box-and-strip plot of the five tissue-level differences linear diffusion - PCA
per setting (each the mean over three seeds), PuOr colours by sign; F6-N1 (key of C on white, clear of data and grid); F6-N2 (example
tissues moved up and enlarged to 20 mm); F6-N3 (letter E aligned with C); F6-N4 (C titled "Difference per setting"); NG-5 (family key
under D); NG-7 (sentence case); NG-10 (map titles 2 mm above their maps).
Data: results/newdata_sim_ari_table.csv (A, B), the run records results/newdata_runs_*.jsonl read with scripts/newdata_stats.py:load
(C: per-tissue differences, the same computation as results/newdata_sim_delta.csv, whose means they reproduce; checked below),
results/paper_review_numbers.json (D_reduced, D); scripts/simulate_domains.py:domain_map (E, replicate 0).
Writes docs/figures/nar_fig6_simulation_v10.pdf/.png.
python scripts/make_fig_simulation_v10.py"""
import csv, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v11 as S
plt = S.plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import ListedColormap
from simulate_domains import domain_map
from newdata_stats import load as load_sim_runs

S.setup()
OUT = os.path.join(ROOT, "docs", "figures")
PT_PER_MM = 72 / 25.4
A_P, B_P = [1, 2, 4, 7], [3, 5, 8, 12, 20]
rows = list(csv.DictReader(open(os.path.join(ROOT, "results", "newdata_sim_ari_table.csv"))))
ari = {(r["method"], r["geometry"], int(r["param"])): float(r["ari_mean"]) for r in rows if r["design"].startswith("full")}
delta = {(d["geometry"], int(d["param"])): float(d["delta"]) for d in csv.DictReader(open(os.path.join(ROOT, "results", "newdata_sim_delta.csv")))}
red = json.load(open(os.path.join(ROOT, "results", "paper_review_numbers.json")))["D_reduced"]

# per-tissue differences (mean over seeds of each method, then linear diffusion - PCA), as scripts/newdata_stats.py
d, _ = load_sim_runs()
SETTINGS = [("A", p) for p in A_P] + [("B", p) for p in B_P]
per = {}
for g, p in SETTINGS:
    s = d[(d.geometry == g) & (d.param == p)]
    lde, pca = s[s.method == "linear_diffusion"].groupby("rep").ari.mean(), s[s.method == "pca_gmm"].groupby("rep").ari.mean()
    reps = sorted(set(lde.index) & set(pca.index)); per[(g, p)] = np.array([lde[r] - pca[r] for r in reps])
    assert len(reps) == 5 and abs(per[(g, p)].mean() - delta[(g, p)]) < 1e-12, (g, p)
    assert (s[s.method.isin(["linear_diffusion", "pca_gmm"])].groupby(["method", "rep"]).size() == 3).all(), (g, p)


def ax_mm(fig, x, y, w, h):
    W, H = fig.get_size_inches() / S.MM
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def text_mm(fig, x, y, s, **kw):
    W, H = fig.get_size_inches() / S.MM
    return fig.text(x / W, 1 - y / H, s, **kw)


ORDER = ["linear_diffusion", "anisost", "pca_gmm", "histar", "spagcn", "banksy_l0.8", "banksy_l0.2", "nichepca"]
STY = {"linear_diffusion": dict(lw=2.0, ls="-", marker="o", mfc=S.FREE),
       "anisost": dict(lw=1.0, ls=":", marker="s", mfc=S.FREE),
       "pca_gmm": dict(lw=1.0, ls="-.", marker="o", mfc="white"),
       "histar": dict(lw=1.0, ls="-", marker="s", mfc=S.DEEP),
       "spagcn": dict(lw=1.0, ls=":", marker="D", mfc="white"),
       "banksy_l0.8": dict(lw=1.0, ls="-", marker="^", mfc=S.STAT),
       "banksy_l0.2": dict(lw=1.0, ls=":", marker="^", mfc="white"),
       "nichepca": dict(lw=1.0, ls="--", marker="D", mfc=S.STAT)}
JIT = dict(zip(ORDER, np.linspace(-0.15, 0.15, len(ORDER))))

H = 130.0
fig = S.figure(H); W_, H_ = fig.get_size_inches() / S.MM
# ---------------- row 1: method key, A, B, C
TOP, AXH = 15.5, 38.0
XA, XB, WAB = 12.0, 60.0, 44.0                  # V10 (V9: 12, 64, 47)
axA = ax_mm(fig, XA, TOP, WAB, AXH)
axB = ax_mm(fig, XB, TOP, WAB, AXH)
for ax, geo, ps, xl, ttl in ((axA, "A", A_P, "Band repeats (m)", "Layered bands"), (axB, "B", B_P, "Block side in spots (w)", "Random blocks")):
    x = np.arange(len(ps))
    for m in ORDER:
        st = dict(STY[m]); mfc = st.pop("mfc")
        yv = [ari.get((m, geo, p), np.nan) for p in ps]
        ax.plot(x + JIT[m], yv, color=S.FAMILY[m], ms=3.2, mfc=mfc, mec=S.FAMILY[m], mew=0.8, label=S.LAB[m],
                zorder=4 if m == "linear_diffusion" else 3, **st)
    ax.set_xticks(x, [str(p) for p in ps]); ax.set_xlabel(xl, labelpad=2); ax.set_ylim(0.2, 1.03); ax.set_xlim(-0.45, len(ps) - 0.55)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0]); ax.grid(axis="y"); ax.set_axisbelow(True)
    ax.set_title(ttl, fontsize=S.PT_TITLE, fontweight="bold", pad=3)
axA.set_ylabel("Mean ARI", labelpad=2); axB.set_yticklabels([])
axA.text(3.3, 0.24, "Narrower bands →", fontsize=S.PT_LABEL, color=S.INK2, ha="right", va="bottom")
h, l = axA.get_legend_handles_labels()
fig.legend(h, l, loc="upper left", ncol=4, frameon=False, bbox_to_anchor=(5.0 / W_, 1 - 1.0 / H_), handlelength=2.6, columnspacing=1.2,
           handletextpad=0.4, labelspacing=0.3, borderaxespad=0, borderpad=0, fontsize=S.PT_LABEL)
# C: box-and-strip of the five tissue-level differences per setting
XC, WC = 123.5, 47.5                            # V10 (V9: 131, 53); right edge at 171 mm
axC = ax_mm(fig, XC, TOP, WC, AXH)
pos = list(range(4)) + [x + 4.8 for x in range(5)]
rng = np.random.default_rng(1)
for p_, key in zip(pos, SETTINGS):
    v = per[key]
    axC.boxplot([v], positions=[p_], widths=0.62, whis=(0, 100), showcaps=False, patch_artist=True, manage_ticks=False,
                boxprops=dict(fc="white", ec=S.INK2, lw=0.5), whiskerprops=dict(color=S.INK2, lw=0.5),
                medianprops=dict(color=S.INK, lw=1.0), flierprops=dict(marker=""), zorder=2)
    jx = p_ + np.linspace(-0.16, 0.16, len(v))[rng.permutation(len(v))]
    assert not np.any(v == 0), key                # every dot is above or below zero (key of C)
    axC.scatter(jx, v, s=9, c=[S.UP if x_ > 0 else S.DOWN for x_ in v], lw=0.4, edgecolors="white", zorder=3)
axC.axhline(0, color=S.INK, lw=0.5, zorder=1); axC.set_ylim(-0.7, 0.32); axC.set_xlim(-0.6, pos[-1] + 0.6)
axC.set_yticks([-0.6, -0.4, -0.2, 0.0, 0.2])
axC.set_xticks(pos, [str(p) for _, p in SETTINGS]); axC.tick_params(axis="x", length=2)
axC.grid(axis="y"); axC.set_axisbelow(True)
axC.set_ylabel("Linear diffusion − PCA (ARI)", labelpad=2)
axC.set_title("Difference per setting", fontsize=S.PT_TITLE, fontweight="bold", pad=3)
xt = axC.get_xaxis_transform()
for x0, x1, lab in ((-0.3, 3.3, "Band repeats (m)"), (4.5, 9.1, "Block side (w)")):
    axC.plot([x0, x1], [-0.135, -0.135], color=S.INK2, lw=0.5, transform=xt, clip_on=False)
    axC.text((x0 + x1) / 2, -0.165, lab, transform=xt, ha="center", va="top", fontsize=S.PT_LABEL)
lgC = axC.legend(handles=[Line2D([], [], marker="o", ls="", mfc=S.UP, mec="white", mew=0.4, ms=4.2, label="Above zero"),
                          Line2D([], [], marker="o", ls="", mfc=S.DOWN, mec="white", mew=0.4, ms=4.2, label="Below zero")],
                 loc="lower left", bbox_to_anchor=(-0.4, -0.50), bbox_transform=axC.transData, frameon=True, fontsize=S.PT_LABEL,
                 handletextpad=0.2, labelspacing=0.3, borderaxespad=0, borderpad=0.35)
lgC.get_frame().set(facecolor="white", edgecolor="none", alpha=1.0); lgC.set_zorder(5)
fig.canvas.draw(); kb = lgC.get_window_extent().transformed(axC.transData.inverted())
for p_, key in zip(pos, SETTINGS):
    assert not any(kb.x0 - 0.3 <= p_ <= kb.x1 + 0.3 and kb.y0 <= v_ <= kb.y1 for v_ in per[key]), ("key covers data", key)

# ---------------- row 2: D heat map with family key, E example tissues
ms = ["bass", "stagate", "graphst", "deepst", "ccst", "spatial_mgcn", "spaceflow"]
M = np.array([red[m] for m in ms], float)
R2 = 80.5                                       # top of the heat map (mm)
CW, RH = 7.6, 5.0                               # V10: cells 7.6 mm wide (V9 8.0)
axD = ax_mm(fig, 24.0, R2, 9 * CW, 7 * RH)
im = axD.imshow(M, cmap=S.ACC, vmin=0, vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        axD.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=S.PT_LABEL, color=S.text_on(S.ACC(M[i, j])))
axD.set_xticks(range(9), [str(p) for p in A_P + B_P]); axD.xaxis.tick_top(); axD.tick_params(length=0, pad=1.5)
axD.set_yticks(range(len(ms)), [S.LAB[m] for m in ms]); axD.tick_params(axis="y", pad=3.4 * PT_PER_MM)
axD.axvline(3.5, color="white", lw=2.5)
for sp in axD.spines.values(): sp.set_visible(False)
S.family_bar(axD, range(len(ms)), ms, x=-0.5 - 0.27, width=0.15)
axD.text(1.5, -0.5 - 4.6 / RH, "Band repeats (m)", ha="center", va="bottom", fontsize=S.PT_LABEL)
axD.text(6.0, -0.5 - 4.6 / RH, "Block side (w)", ha="center", va="bottom", fontsize=S.PT_LABEL)
text_mm(fig, 24.0 + 4.5 * CW, R2 - 10.5, "Seven slower methods in one tissue", ha="center", va="bottom", fontsize=S.PT_TITLE, fontweight="bold")
cax = ax_mm(fig, 24.0 + 9 * CW + 2.5, R2, 2.2, 7 * RH)
cb = fig.colorbar(im, cax=cax, ticks=[0, 0.5, 1]); cb.outline.set_linewidth(0.5); cb.ax.tick_params(length=2)
cb.ax.set_yticklabels(["0", "0.5", "1"]); cb.set_label("ARI", labelpad=4)   # V10: 4 pt (V9 2; "ARI" was 0.7 mm from "0.5")
S.family_key(fig, 5.0, R2 + 7 * RH + 3.0, ncol=3)
# E: example tissues (replicate 0), 20 mm maps, titles 2 mm above each map
cm6 = ListedColormap(S.LAYERS[:6])
ex = [(1, 1, "Bands (m = 1)"), (1, 7, "Bands (m = 7)"), (2, 3, "Blocks (w = 3)"), (2, 20, "Blocks (w = 20)")]   # V11: no commas; "with" made the last title 23 mm, wider than its 20 mm map
EX0, EY0, EW, EGX, EGY = 124.0, R2 - 3.0, 20.0, 7.0, 8.0     # V10 (V9: x 133, gap 9); right edge at 171 mm
for k, (g, p, t) in enumerate(ex):
    r, c = divmod(k, 2)
    ax = ax_mm(fig, EX0 + c * (EW + EGX), EY0 + r * (EW + EGY), EW, EW)
    ax.imshow(domain_map(g, p, 0), cmap=cm6, vmin=-0.5, vmax=5.5, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values(): s_.set_visible(True); s_.set_linewidth(0.5)
    ax.annotate(t, xy=(0.5, 1), xycoords="axes fraction", xytext=(0, 2.0 * PT_PER_MM), textcoords="offset points", ha="center",
                va="bottom", fontsize=S.PT_LABEL)
text_mm(fig, EX0 + EW + EGX / 2, R2 - 10.5, "Simulated tissues", ha="center", va="bottom", fontsize=S.PT_TITLE, fontweight="bold")
# panel letters: A, B, C on the title line of row 1; D and E on the title line of row 2 (E above C's letter)
yl1, yl2 = TOP - 5.3, R2 - 14.2
for s, x, y in (("A", 1.0, yl1), ("B", XB - 5.5, yl1), ("C", XC - 14.0, yl1), ("D", 1.0, yl2), ("E", XC - 14.0, yl2)):
    S.letter(fig, x, y, s)
S.save(fig, os.path.join(OUT, "nar_figS_simulation_v11"))
print("per-tissue differences:", {f"{g}{p}": np.round(v, 3).tolist() for (g, p), v in per.items()})
