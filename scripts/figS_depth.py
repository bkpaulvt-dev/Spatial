"""Supplementary Figure S7 of manuscript V11 (depth test, B2): a standalone redraw of the figure that scripts/v9_analysis.py (fig_b2)
saved as docs/figures/nar_figS_depth_v9. Same numbers: the per-section thinning series are rebuilt from results/v9_b2/depth.jsonl exactly
as v9_analysis.b2 does (and asserted against results/v9_b2/summary.json); the full-depth points of the real datasets are read from
results/supp/ari.tex (matched-clustering means of linear diffusion and PCA) and results/supp/qc.tex (median counts), as fig_b2 does (and
asserted against results/v9_b2/real_median_counts.json). Writes no results file.

V11 drawing changes (to-do S9-5 to S9-9, V9-G6, V9-G7, V9-G11):
  S9-5  one colour per dataset (no dataset colours existed in figstyle, so DATASET below defines them; Tol muted hues, none of the
        three family colours): the breast cancer series and diamond share one colour, the three Stereo-seq sections and the Stereo-seq
        diamond share another (sections told apart by marker and line style); DLPFC, STARmap and MERFISH diamonds in their own colours.
  S9-6  direct labels next to every series and diamond; the key below the plot is gone (V9-G11: no key in or under the plot area).
  S9-7  one tick format: 100, 300, 1000, 3000, 10000 (V9 mixed "1000" and "10,000").
  S9-8  the thinning points at the same target depth are dodged sideways (series offsets of 1.3 mm on the log axis) so their SD bars
        do not overlap; bars are 0.75 pt in the series colour without caps.
  S9-9 / V9-G6 / V9-G7  labels and axis titles in sentence case without commas: y title "ARI difference (linear diffusion − PCA)".
Size: 106 x 82 mm (V9 84 mm wide): the plot area keeps V9's width and grows into the space of the old key; a 20 mm right margin
holds the direct labels of the full-depth points.
python scripts/figS_depth.py -> docs/figures/figS_depth.pdf|png"""
import json, os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle as S
plt = S.plt
from matplotlib.transforms import offset_copy
S.setup()
R = lambda *p: os.path.join(ROOT, "results", *p)

# ------------------------------------------------------------------ data (as v9_analysis.b2 and fig_b2)
d = pd.DataFrame([json.loads(l) for l in open(R("v9_b2", "depth.jsonl"))]); d["target"] = d["target"].fillna(0).astype(int)
p = d.pivot_table(index=["dataset", "section", "target", "thin_seed"], columns="method", values=["ARI", "median_counts"]).reset_index()
p.columns = ["_".join([c for c in col if c]) for col in p.columns]
p["gain"] = p["ARI_linear_diffusion"] - p["ARI_pca_gmm"]
g = p.groupby(["dataset", "section", "target"]).agg(gain=("gain", "mean"), gain_sd=("gain", "std"), med=("median_counts_linear_diffusion", "mean"),
                                                     n=("gain", "size")).reset_index()
secs = list(dict.fromkeys(zip(g.dataset, g.section)))
ref = pd.DataFrame(json.load(open(R("v9_b2", "summary.json")))["per_section_target"])
chk = g.merge(ref, on=["dataset", "section", "target"], suffixes=("", "_ref"))
assert len(chk) == len(g) == len(ref)
for c in ("gain", "med"):
    assert np.allclose(chk[c], chk[c + "_ref"], rtol=0, atol=1e-12), c
assert np.allclose(chk.gain_sd.fillna(-1), chk.gain_sd_ref.fillna(-1), rtol=0, atol=1e-12)

ari = open(R("supp", "ari.tex")).read()
def row(nm):
    c = [x.strip() for x in [l for l in ari.splitlines() if l.startswith(nm + " &")][0].replace("\\\\", "").split("&")]
    return [float(x) for x in c[1:11]]
Lr, Pr = row("Linear diffusion"), row("PCA")
med = {}
for l in open(R("supp", "qc.tex")):
    c = [x.strip() for x in l.replace("\\\\", "").split("&")]
    if len(c) > 3 and c[0] != "Section":
        ds = next((k for k in ("DLPFC", "STARmap", "MERFISH", "Breast", "Stereo") if c[0].startswith(k)), None)
        if ds:
            med.setdefault({"Breast": "Breast cancer", "Stereo": "Stereo-seq"}.get(ds, ds), []).append(float(c[3]))
med = {k: float(np.median(v)) for k, v in med.items()}
mref = json.load(open(R("v9_b2", "real_median_counts.json")))
assert set(med) == set(mref) and all(np.isclose(med[k], mref[k], rtol=0, atol=1e-9) for k in med), (med, mref)
real = {"DLPFC": (Lr[1] - Pr[1], med["DLPFC"]), "STARmap": (Lr[3] - Pr[3], med["STARmap"]), "MERFISH": (Lr[5] - Pr[5], med["MERFISH"]),
        "Breast cancer": (Lr[7] - Pr[7], med["Breast cancer"]), "Stereo-seq": (Lr[9] - Pr[9], med["Stereo-seq"])}

# ------------------------------------------------------------------ style
# none of these is a brain-region (CCF), family or layer colour; smallest difference of any pair for colour-blind readers 12.3 (target 8)
DATASET = {"DLPFC": "#333333", "STARmap": "#C98500", "MERFISH": "#7B3FA0", "Breast cancer": "#D81B60", "Stereo-seq": "#1E88E5"}
DSN = {"brca": "Breast cancer", "stereo": "Stereo-seq"}
SERIES = {("brca", "block_a_1"): dict(lab="Breast cancer A1", m="o", ls="-"),
          ("stereo", "E9.5_E1S1"): dict(lab="Stereo-seq E9.5 E1S1", m="o", ls="-"),
          ("stereo", "E10.5_E1S1"): dict(lab="Stereo-seq E10.5 E1S1", m="s", ls=(0, (4, 1.5))),
          ("stereo", "E10.5_E2S1"): dict(lab="Stereo-seq E10.5 E2S1", m="^", ls=(0, (1.2, 1.2)))}
assert set(SERIES) == set(secs), secs
DODGE = {("stereo", "E9.5_E1S1"): -1.5, ("brca", "block_a_1"): -0.5, ("stereo", "E10.5_E1S1"): 0.5, ("stereo", "E10.5_E2S1"): 1.5}
DODGE300 = {**DODGE, ("brca", "block_a_1"): 0.5, ("stereo", "E10.5_E1S1"): -0.5}   # at 300 breast cancer right of E10.5 E1S1 (clear of the MERFISH diamond)
DODGE_MM = 1.3                                         # mm between neighbouring series at one target depth


W_, H_ = 104.0, 80.0                                  # V11: 20 mm right margin for the direct labels of the full-depth points
AX = dict(x=16.0, y=2.0, w=67.0, h=H_ - 2.0 - 13.0)  # plot area in mm from the top-left of the page (as wide as V9's)
fig = S.figure(H_, W_)
ax = fig.add_axes([AX["x"] / W_, 1 - (AX["y"] + AX["h"]) / H_, AX["w"] / W_, AX["h"] / H_])
XL, YL = (28, 30000), (-0.2, 0.45)
ax.set_xscale("log"); ax.set_xlim(*XL); ax.set_ylim(*YL)
mm_dec = AX["w"] / np.log10(XL[1] / XL[0])            # mm per decade on the x axis
dodge = lambda key, x, t: x * 10 ** ((DODGE300 if t == 300 else DODGE)[key] * DODGE_MM / mm_dec)

ax.axhline(0, color="#9E9E9E", lw=0.5, zorder=0)
ends = {}
for key in secs:
    ds, sec = key
    st = SERIES[key]; col = DATASET[DSN[ds]]
    s = g[(g.dataset == ds) & (g.section == sec)].sort_values("med")
    x = np.array([dodge(key, v, t) if t != 0 else v for v, t in zip(s.med, s.target)])     # thinned points dodged; the full-depth point is not
    ax.plot(x, s.gain, color=col, lw=1.0, ls=st["ls"], zorder=2)
    for xi, yi, sd, t in zip(x, s.gain, s.gain_sd, s.target):
        if t != 0 and np.isfinite(sd):
            ax.plot([xi, xi], [yi - sd, yi + sd], color=col, lw=0.75, solid_capstyle="butt", zorder=2.5)
    ax.plot(x, s.gain, ls="none", marker=st["m"], ms=3.6 if st["m"] != "^" else 4.0, mfc=col, mec="white", mew=0.4, zorder=3)
    ends[key] = (x, s.gain.to_numpy(), s.target.to_numpy())
for nm, (gn, m_) in real.items():
    ax.plot(m_, gn, marker="D", ms=4.2, mfc="white", mec=DATASET[nm], mew=1.2, ls="none", zorder=4)

# ------------------------------------------------------------------ direct labels (offsets in mm from the anchor point)
def lab(x, y, s, dx, dy, ha, va="center_baseline", mark=None):
    """Black label on a white patch; mark = (marker, colour) draws the series marker left of the text."""
    tr = offset_copy(ax.transData, fig=fig, x=dx / 25.4 * 72, y=dy / 25.4 * 72, units="points")
    t = ax.text(x, y, s, ha=ha, va=va, fontsize=S.PT_LABEL, color=S.INK, zorder=1.5, transform=tr, bbox=dict(fc="white", ec="none", pad=0.6))
    if mark:
        fig.canvas.draw(); bb = t.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transData.inverted())
        ym = ax.transData.inverted().transform((0, np.mean(ax.transData.transform([(x, bb.y0), (x, bb.y1)])[:, 1])))[1]
        ax.plot(bb.x0, ym, marker=mark[0], ms=3.6 if mark[0] != "^" else 4.0, mfc=mark[1], mec="white", mew=0.4, ls="none", zorder=3,
                transform=offset_copy(ax.transData, fig=fig, x=-1.7 / 25.4 * 72, y=0, units="points"))
    return t
# series: at the left end (lowest depth), right-aligned; the breast cancer series above its line in the middle (the MERFISH and STARmap
# diamonds sit left of its first point)
xl0 = min(ends[k][0].min() for k in secs if k[0] == "stereo")          # one right edge for the three Stereo-seq section labels
for key in secs:
    x, y, t = ends[key]; i0 = int(np.argmin(x))
    if key[0] == "brca":
        continue
    dy = {("stereo", "E10.5_E1S1"): 0.0, ("stereo", "E9.5_E1S1"): 0.9, ("stereo", "E10.5_E2S1"): -1.1}[key]
    lab(xl0, y[i0], SERIES[key]["lab"].replace("Stereo-seq ", ""), -2.0, dy, "right", mark=(SERIES[key]["m"], DATASET["Stereo-seq"]))
    if key == ("stereo", "E10.5_E1S1"):          # dataset header above the three Stereo-seq section labels
        lab(xl0, y[i0], "Stereo-seq", -2.0, 4.4, "right")
xb, yb, _ = ends[("brca", "block_a_1")]
lab(xb[1], yb[1], "Breast cancer A1", 4.0, 2.2, "left", va="bottom", mark=("o", DATASET["Breast cancer"]))
POS = {"MERFISH": (-2.2, 0.0, "right"), "STARmap": (2.2, 0.0, "left"), "DLPFC": (2.2, 0.0, "left"),
       "Breast cancer": (2.2, 0.0, "left"), "Stereo-seq": (0.0, -3.6, "center")}
for nm, (gn, m_) in real.items():
    dx, dy, ha = POS[nm]
    lab(m_, gn, nm, dx, dy, ha)

ax.set_xticks([100, 300, 1000, 3000, 10000], ["100", "300", "1000", "3000", "10000"]); ax.minorticks_off()
ax.set_xlabel("Median counts per spot or cell", labelpad=3)
ax.set_ylabel("ARI difference (linear diffusion − PCA)", labelpad=3)
ax.set_yticks([-0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4], ["−0.2", "−0.1", "0", "0.1", "0.2", "0.3", "0.4"])
ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True)

fig.canvas.draw()
small = [t.get_text() for t in fig.findobj(plt.Text) if t.get_text().strip() and t.get_fontsize() < S.PT_LABEL]
assert not small, small
# overlap check: label boxes against each other and against every marker (2.0 mm boxes around points)
REN = fig.canvas.get_renderer(); px_mm = fig.dpi / 25.4
labs = [t for t in ax.texts]
bbs = [t.get_window_extent(REN) for t in labs]
for i in range(len(bbs)):
    for j in range(i + 1, len(bbs)):
        if bbs[i].overlaps(bbs[j]):
            print("LABEL OVERLAP:", labs[i].get_text(), "/", labs[j].get_text())
pts = [ax.transData.transform((xi, yi)) for x, y, _ in ends.values() for xi, yi in zip(x, y)] + \
      [ax.transData.transform((m_, gn)) for gn, m_ in real.values()]
for t, bb in zip(labs, bbs):
    for (u, v) in pts:
        dxp = max(0, bb.x0 - u, u - bb.x1); dyp = max(0, bb.y0 - v, v - bb.y1)
        if np.hypot(dxp, dyp) / px_mm < 1.0:
            print(f"LABEL NEAR MARKER ({np.hypot(dxp, dyp) / px_mm:.2f} mm): {t.get_text()}")
    if bb.x1 > fig.bbox.x1 - 1 * px_mm:
        print("LABEL PAST THE PAGE:", t.get_text())
    for ln in ax.lines:
        xy = ln.get_xydata()
        if len(xy) < 2 or ln.get_linestyle() == "None": continue
        D = ax.transData.transform(xy)
        for a_, b_ in zip(D[:-1], D[1:]):
            q = np.linspace(0, 1, 200)[:, None] * (b_ - a_) + a_
            dd = np.hypot(np.maximum(0, np.maximum(bb.x0 - q[:, 0], q[:, 0] - bb.x1)), np.maximum(0, np.maximum(bb.y0 - q[:, 1], q[:, 1] - bb.y1))).min()
            if dd / px_mm < 0.6:
                print(f"LABEL NEAR LINE ({dd / px_mm:.2f} mm): {t.get_text()}"); break
MK = [(ax.transData.transform((xi, yi)), 0.75, k) for k, (x, y, _) in ends.items() for xi, yi in zip(x, y)] + \
     [(ax.transData.transform((m_, gn)), 1.15, nm) for nm, (gn, m_) in real.items()]
for i in range(len(MK)):
    for j in range(i + 1, len(MK)):
        if MK[i][2] != MK[j][2] and np.hypot(*(MK[i][0] - MK[j][0])) / px_mm < MK[i][1] + MK[j][1]:
            print(f"MARKERS TOUCH: {MK[i][2]} / {MK[j][2]} ({np.hypot(*(MK[i][0] - MK[j][0])) / px_mm:.2f} mm)")
S.save(fig, os.path.join(ROOT, "docs", "figures", "figS_depth"), max_width_mm=W_ + 2.0)
for key in secs:
    x, y, t = ends[key]; print(key, np.round(y, 3).tolist())
print({k: (round(v[0], 3), v[1]) for k, v in real.items()})
