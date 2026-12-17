"""Manuscript V11: copy of scripts/make_fig_protocol_v10.py (Figure 4, clustering protocol) with the label and layout fixes of the
one-week plan; data, numbers and asserts unchanged. Writes docs/figures/nar_fig_protocol_v11.pdf/.png.
- F4-1 / V9-G6: box labels in sentence case ("Largest gain", "Largest drop"), their text starts 1.0 mm right of the box's outer edge.
- V9-G9: the A row boxes sit on the row edges (black line over the white cell line), 0.5 mm inside the A columns.
- F4-2 / V9-G10: the PuOr colour bar of A moves from the D row to under A ("Lower" and "Higher" beside its ends).
- F4-3: D marks: default = 2.0 mm ring (outer diameter, 0.6 pt line, white fill), matched = 1.2 mm filled dot drawn on top.
- F4-4 / V9-G7: keys "Default clustering", "Matched clustering"; colour bar label "Matched minus default" (no ", A" / ", D").
- F4-5: B whiskers 0.75 pt in the method's family colour, no caps.
- V10-G2: panel letters at x = 1.0 mm (first column) and the same top as the Figure 5 and 6 letters (first row).

V10 notes: Figure 4 of manuscript V10 (clustering protocol; file name still fig3): the V9 figure (scripts/make_fig_protocol_v9.py) rebuilt at
172 mm wide with scripts/figstyle_v10.py (8 pt labels, 9 pt bold titles, 10 pt bold letters, Arial), placed at natural size.

V10 layout (content 170 mm; S.save adds 1 mm per side): the dataset headers of A are turned by 90 degrees (two lines: dataset, n), as in
Figure 2 V10, so the dataset columns are 10.5 mm wide instead of 14.5 mm; this frees the width for B and C at 172 mm. D (dumbbell) keeps
the second row with the keys at its right. Panels, colours, boxes and numbers are those of V9.
(A) change in mean ARI, matched minus default clustering, per dataset and for all data (equal-weight mean of the seven donor or study
effects); boxes on the largest gain (NichePCA) and the largest drop (SEDR); (B) the "All" change with its 95% hierarchical-bootstrap
interval; (C) share of the 24 sections in which matched clustering was higher, equal or lower; (D) default and matched mean ARI per method.
Same inputs as scripts/make_fig_protocol_v9.py; asserts results/v8_fig3_numbers.json and results/v9_fig3_numbers.json (writes no file).
python scripts/make_fig_protocol_v10.py"""
import json, os, sys
import numpy as np
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v11 as S
plt = S.plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.transforms import Affine2D
S.setup()
R = lambda f: os.path.join(ROOT, "results", f)
src = open(os.path.join(HERE, "stats_cluster_aware.py")).read()
ns = {"__file__": os.path.join(HERE, "stats_cluster_aware.py"), "__name__": "stats_v9f3"}
os.environ.pop("STATS_EXCLUDE", None); os.environ.pop("STATS_SOURCE", None)
exec(compile(src[:src.index("test_sec = SEC[")], "stats_cluster_aware.py", "exec"), ns)
series, ROB, STD, SEC = ns["series"], ns["ROB"], ns["STD"], ns["SEC"]
mm = json.load(open(R("v3_paired_effects.json")))["matched_minus_default"]
DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}
NS = {"dlpfc": 12, "starmap": 3, "merfish": 5, "brca": 1, "stereo": 3}
CLU = dict(zip(zip(SEC.dataset, SEC.slice), SEC.cluster))


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); n_ = len(p); adj = np.empty(n_); run = 0.0
    for k, i in enumerate(o):
        run = max(run, min(1.0, (n_ - k) * p[i])); adj[i] = run
    return adj


def group_mean(d):                                   # equal-weight mean of the cluster (donor or study) means
    by = {}
    for k, v in d.items(): by.setdefault(CLU[k], []).append(v)
    return float(np.mean([np.mean(v) for v in by.values()])), len(by)


rows = []
for m in mm:
    a_, b_ = series(STD[m] if m != "linear_diffusion" else "linear_diffusion_single_gmm"), series(ROB[m])
    keys = [k for k in a_ if k in b_]
    d = {k: b_[k] - a_[k] for k in keys}
    v = np.array(list(d.values()))
    per = {ds: float(np.mean([x for (dd, _), x in d.items() if dd == ds])) for ds in DS if any(dd == ds for dd, _ in d)}
    dflt, ng = group_mean({k: a_[k] for k in keys}); mtch, _ = group_mean({k: b_[k] for k in keys})
    rows.append(dict(m=m, per=per, gw=mm[m]["group_weighted"], up=int((v > 0).sum()), down=int((v < 0).sum()), n=len(v),
                     p=float(wilcoxon(v).pvalue) if np.any(v != 0) else 1.0, default=dflt, matched=mtch, groups=ng))
for r, a in zip(rows, holm([r["p"] for r in rows])):
    r["p_holm"] = float(a)
rows.sort(key=lambda r: -r["gw"]["d"])
n = len(rows)
# the numbers of V8 are unchanged
v8 = json.load(open(R("v8_fig3_numbers.json")))
assert list(v8) == [r["m"] for r in rows]
for r in rows:
    o = v8[r["m"]]
    assert o["up"] == r["up"] and o["down"] == r["down"] and o["n"] == r["n"], r["m"]
    assert np.isclose(o["p_holm"], r["p_holm"], atol=1e-12) and all(np.isclose(o["gw"][k], r["gw"][k], atol=1e-12) for k in ("d", "lo", "hi"))
    assert set(o["per"]) == set(r["per"]) and all(np.isclose(o["per"][k], r["per"][k], atol=1e-12) for k in o["per"])
    assert r["groups"] == 7 and np.isclose(r["matched"] - r["default"], r["gw"]["d"], atol=1e-9), (r["m"], r["matched"] - r["default"], r["gw"]["d"])
assert not any(r["p_holm"] < 0.05 for r in rows)
v9 = json.load(open(R("v9_fig3_numbers.json")))["D_default_matched"]      # V10: the V9 numbers of D are unchanged
assert list(v9) == [r["m"] for r in rows]
for r in rows:
    assert all(np.isclose(v9[r["m"]][k], r[k2], rtol=0, atol=1e-12) for k, k2 in (("default", "default"), ("matched", "matched"))), r["m"]
    assert np.isclose(v9[r["m"]]["change"], r["gw"]["d"], rtol=0, atol=1e-12), r["m"]

# ------------------------------------------------------------------ canvas in mm (content 170 mm; S.save adds 1 mm per side)
RH = 3.9
CW, GAP, CWA = 10.5, 1.5, 10.5                       # V10: rotated headers, so 10.5 mm columns (V9 14.5 and 13.0)
XLAB, XBAR, XA = 21.2, 23.2, 25.7
xs = [XA + j * CW for j in range(5)] + [XA + 5 * CW + GAP]; ws = [CW] * 5 + [CWA]
XAE = xs[-1] + CWA                                    # right edge of A (90.2)
XB0, XB1 = 109.0, 139.0
XC0, XC1 = XB1 + 3.5, 167.0
Y1 = 22.0
Y2T = Y1 + 14 * RH + 16.5; Y2 = Y2T + 6.0
W, H = 170.0, round(Y2 + 14 * RH + 11.5, 1)
fig = S.figure(H, W); fig.set_dpi(600)
ov = fig.add_axes([0, 0, 1, 1]); ov.set_xlim(0, W); ov.set_ylim(0, H); ov.set_axis_off()
for sp in ov.spines.values(): sp.set_visible(False)
KB = 0.5 / 0.12; TB = Affine2D().scale(KB) + ov.transData
TICK = dict(length=0, pad=6)                         # no tick marks; labels 2 mm from the axis line (NG-10)
EM = S.PT_LABEL * 25.4 / 72                          # 1 em at 8 pt, in mm


def rect(x, y, w, h, **kw):
    ov.add_patch(Rectangle((x, H - y - h), w, h, **kw))


def text(x, y, s, **kw):
    kw.setdefault("fontsize", S.PT_LABEL)
    return ov.text(x, H - y, s, **kw)


HALF_LINE = 0.6 * 25.4 / 72                          # half of the 1.2 pt box line, in mm


def box(x, y, w, h, label=None, where="right"):
    return S.box(ov, x / KB, (H - y - h) / KB, w / KB, h / KB, label=label, where=where, transform=TB,
                 label_gap_mm=1.0 + HALF_LINE)


def axes_mm(x, y, w, h):
    ax = fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H]); ax.patch.set_alpha(0); return ax


def letter(x, y, s):
    # V11 (V10-G2): no 0.3 mm clamp; the canvas edge is the crop edge, so x = 0 gives x = 1.0 mm in the saved file (1 mm margin)
    text(x, y, s, fontsize=S.PT_LETTER, fontweight="bold", ha="left", va="top")


def title(x, y, s, ha="left"):
    text(x, y, s, fontsize=S.PT_TITLE, fontweight="bold", ha=ha, va="top")


def legend_mm(handles, labels, x_mm, y_mm, ncol=1, **kw):
    return fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(x_mm / W, 1 - y_mm / H), ncol=ncol, fontsize=S.PT_LABEL,
                      handletextpad=2.0 / EM, borderaxespad=0, borderpad=0, frameon=False, labelspacing=0.35, **kw)


LIM = 0.4
# A
letter(0, 0, "A"); title(4.5, 0.25, "Matched minus default clustering")
for i, r in enumerate(rows):
    text(XLAB, Y1 + i * RH + RH / 2, S.LAB[r["m"]], ha="right", va="center_baseline")
    rect(XBAR, Y1 + i * RH, 1.5, RH, fc=S.FAMILY[r["m"]], lw=0)
    for j, c in enumerate(DS + ["all"]):
        v = r["gw"]["d"] if c == "all" else r["per"].get(c, np.nan)
        fc = S.SIGNED((v + LIM) / (2 * LIM))
        rect(xs[j], Y1 + i * RH, ws[j], RH, fc=fc, ec="white", lw=0.6)
        lab = "0.00" if abs(v) < 0.005 else f"{v:+.2f}".replace("-", "−")
        text(xs[j] + ws[j] / 2, Y1 + i * RH + RH / 2, lab, ha="center", va="center_baseline", color=S.text_on(fc),
             fontweight="bold" if c == "all" else "normal", gid="cellval")
for j, h_ in enumerate([f"{DSN[c]}\nn = {NS[c]}" for c in DS] + ["All\n7 groups"]):
    text(xs[j] + ws[j] / 2, Y1 - 2.0, h_, ha="center", va="bottom", rotation=90, multialignment="left", linespacing=1.15)
for name, lab in (("nichepca", "Largest gain"), ("sedr", "Largest drop")):     # V11: sentence case (F4-1, V9-G6)
    i = [r["m"] for r in rows].index(name)
    box(XA + 0.5, Y1 + i * RH, XAE - XA - 1.0, RH, label=lab, where="right")    # V11: on the row edges (V10: 0.15 mm inside)
# V11 (F4-2, V9-G10): the colour bar of A sits under A (V10: in the D row, about 90 mm from A)
CBW = 40.0; XCB = (XA + XAE) / 2 - CBW / 2; YCB = Y1 + n * RH + 3.0
cax = axes_mm(XCB, YCB, CBW, 2.5)
cb = fig.colorbar(plt.cm.ScalarMappable(cmap=S.SIGNED, norm=plt.Normalize(-LIM, LIM)), cax=cax, orientation="horizontal",
                  ticks=[-0.4, -0.2, 0, 0.2, 0.4])
cb.ax.set_xticklabels(["−0.4", "−0.2", "0", "0.2", "0.4"]); cb.outline.set_linewidth(0.5); cb.ax.tick_params(length=0, pad=2)
cb.set_label("Matched minus default", labelpad=2)    # V11 (V9-G7): no ", A"
text(XCB - 1.5, YCB + 1.25, "Lower", ha="right", va="center_baseline", color=S.DOWN)
text(XCB + CBW + 1.5, YCB + 1.25, "Higher", ha="left", va="center_baseline", color=S.UP)
# B
axB = axes_mm(XB0, Y1, XB1 - XB0, n * RH)
letter(XB0 - 2.0, 0, "B"); title(XB0 + 2.5, 0.25, "All groups")
axB.axvline(0, color=S.INK, lw=0.5, zorder=1)
for i, r in enumerate(rows):
    g = r["gw"]
    axB.barh(i, g["d"], height=0.62, color=S.UP if g["d"] > 0 else S.DOWN, lw=0, zorder=2)
    axB.plot([g["lo"], g["hi"]], [i, i], color=S.FAMILY[r["m"]], lw=0.75, zorder=3, solid_capstyle="butt")   # V11 (F4-5): no caps
    if r["p_holm"] < 0.05:
        axB.text(g["hi"] + 0.01, i, "*", ha="left", va="center")
axB.set_ylim(n - 0.5, -0.5); axB.set_yticks([]); axB.spines["left"].set_visible(False)
lo_min = min(r["gw"]["lo"] for r in rows); hi_max = max(r["gw"]["hi"] for r in rows)
assert lo_min > -0.25 and hi_max < 0.25
axB.set_xlim(-0.25, 0.25); axB.set_xticks([-0.2, 0, 0.2], ["−0.2", "0", "0.2"])
axB.set_xticks([-0.1, 0.1], minor=True); axB.tick_params(which="minor", length=0)
axB.grid(axis="x", which="both", color=S.GRID, lw=0.25); axB.set_axisbelow(True); axB.tick_params(**TICK)
axB.set_xlabel("Change in mean ARI\n(95% interval)", labelpad=3)
# C
axC = axes_mm(XC0, Y1, XC1 - XC0, n * RH)
letter(XC0 - 2.0, 0, "C"); title(XC0 + 2.5, 0.25, "Sections")
for i, r in enumerate(rows):
    u, d_ = r["up"] / r["n"], r["down"] / r["n"]
    axC.barh(i, u, height=0.62, color=S.UP, lw=0); axC.barh(i, 1 - u - d_, left=u, height=0.62, color=S.NA, lw=0)
    axC.barh(i, d_, left=1 - d_, height=0.62, color=S.DOWN, lw=0)
axC.axvline(0.5, color="white", lw=0.6, ls=(0, (2, 1.5)))
axC.set_ylim(n - 0.5, -0.5); axC.set_yticks([]); axC.spines["left"].set_visible(False); axC.set_xlim(0, 1)
axC.set_xticks([0, 0.5, 1], ["0", "50", "100"]); axC.tick_params(**TICK)
axC.set_xlabel("Share of 24\nsections (%)", labelpad=3)
legend_mm([Rectangle((0, 0), 1, 1, color=c, lw=0) for c in (S.UP, S.NA, S.DOWN)], ["Higher", "Equal", "Lower"], XC0, 5.6,
          handlelength=2.5 / EM, handleheight=2.5 / EM)

# ------------------------------------------------------------------ row 2: D (dumbbell) and the keys
letter(0, Y2T, "D"); title(4.5, Y2T + 0.25, "Default and matched mean ARI")
PT = 72 / 25.4                                       # points per mm
RING_MM, RING_LW, DOT_MM = 2.0, 0.6, 1.2             # V11 (F4-3): ring 2.0 mm outer diameter (0.6 pt line), dot 1.2 mm
RING_MS = RING_MM * PT - RING_LW                     # marker path diameter (pt): outer diameter minus the line width
RING_S, DOT_S = RING_MS ** 2, (DOT_MM * PT) ** 2
axD = axes_mm(XA, Y2, XB0 - XA, n * RH)                # V10: D runs to the left edge of B (81 mm, V9 87 mm)
for i, r in enumerate(rows):
    text(XLAB, Y2 + i * RH + RH / 2, S.LAB[r["m"]], ha="right", va="center_baseline")
    rect(XBAR, Y2 + i * RH, 1.5, RH, fc=S.FAMILY[r["m"]], lw=0)
    c = S.FAMILY[r["m"]]
    axD.plot([r["default"], r["matched"]], [i, i], color="#B1BBD0", lw=1.0, zorder=1, solid_capstyle="butt")
    axD.scatter(r["default"], i, s=RING_S, facecolor="white", edgecolor=c, lw=RING_LW, zorder=3)   # V11 (F4-3): ring under the dot
    axD.scatter(r["matched"], i, s=DOT_S, color=c, lw=0, zorder=4)
axD.set_ylim(n - 0.5, -0.5); axD.set_yticks([]); axD.spines["left"].set_visible(False)
lo = min(min(r["default"], r["matched"]) for r in rows); hi = max(max(r["default"], r["matched"]) for r in rows)
x0_, x1_ = np.floor(lo * 10) / 10, np.ceil(hi * 20) / 20
axD.set_xlim(x0_ - 0.01, x1_ + 0.01)
tk = np.arange(x0_, x1_ + 1e-9, 0.1); axD.set_xticks(tk, [f"{t:.1f}" for t in tk])
axD.set_xticks(np.arange(x0_ + 0.05, x1_ + 1e-9, 0.1), minor=True); axD.tick_params(which="minor", length=0)
axD.grid(axis="x", which="both", color=S.GRID, lw=0.25); axD.set_axisbelow(True); axD.tick_params(**TICK)
axD.set_xlabel("Mean ARI (equal weight of the 7 groups)", labelpad=3)
# keys (right of D); V11: the colour bar moved under A, so the D keys start at the top of D
XK = XB0 + 7.0
dk = [Line2D([], [], ls="", marker="o", ms=RING_MS, mfc="white", mec=S.INK, mew=RING_LW),
      Line2D([], [], ls="", marker="o", ms=DOT_MM * PT, mfc=S.INK, mec=S.INK, mew=0)]
legend_mm(dk, ["Default clustering", "Matched clustering"], XK, Y2 + 0.5, handlelength=2.5 / EM)   # V11 (F4-4): no ", D"
legend_mm([Rectangle((0, 0), 1, 1, color=c, lw=0) for c in (S.DEEP, S.STAT, S.FREE)], [S.FNAME[c] for c in (S.DEEP, S.STAT, S.FREE)],
          XK, Y2 + 12.0, handlelength=2.5 / EM, handleheight=2.5 / EM)

S.save(fig, os.path.join(ROOT, "docs", "figures", "nar_fig_protocol_v11"))
for r in rows:
    print(f"{r['m']:18s} default {r['default']:.3f} matched {r['matched']:.3f} change {r['gw']['d']:+.4f}")
