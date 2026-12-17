"""Manuscript V11 main Figure 4 (the re-clustering figure, Figure 3 in V10) and the pairwise Spearman blocks of Supplementary Table S14.

Reads the stored V10 result (results/v10_recluster/summary.json, written by scripts/v10_unscaled.py); no analysis is rerun.
V11 figure items: "Unscaled" -> "Unchanged" (item 12), no "+" on positive values in B (V10-F3-1), C title (V10-F3-2), one x for all key
swatches and one for all key text (V10-F3-3), sentence-case keys (V9-G6), darker "Unresolved" (F3-2), gap above the whole-brain row (F3-5),
letters at x = 1.0 mm / y = 0.9 mm in the saved file (V10-G2; the canvas is saved with a 1 mm margin).
Outputs: docs/figures/nar_fig_recluster_v11.{pdf,png}, results/supp/v11_recluster_pairs.tex
    python scripts/make_fig_recluster_v11.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from v10_unscaled import UNS, ZS, SHORT, DSN, CLS, rho  # noqa: E402
from v9_analysis import NAME  # noqa: E402
FIGD = os.path.join(ROOT, "docs", "figures")


def fig(o, cls, order, comp, diff, W):
    """Main Figure 4 (V11; V10 Figure 3 with the V11 figure items): A, rank of each method under each clusterer, unscaled and z-scored arms; B, linear diffusion minus each
    method under each clusterer (estimate, coloured by the 95% interval); C, Spearman correlation with the benchmark order per dataset."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    import figstyle_v11 as S; S.setup()
    UNRES = "#E0E0E0"                                             # V11 (F3-2): unresolved cells and key darker than #F7F7F7
    PROB = S.PROB
    n = len(order); ranks = o["ranks"]
    CWA, CWB, RH, GAP = 6.0, 8.4, 4.0, 2.0                       # mm: rank cells, difference cells, row height, gap between the two arms
    XL = 25.0                                                     # row labels end here (right-aligned)
    xa = lambda j: XL + 3.0 + CWA * j + (GAP if cls[j] in ZS else 0)
    XB0 = xa(len(cls) - 1) + CWA + 7.0
    xb = lambda j: XB0 + CWB * j + (GAP if cls[j] in ZS else 0)
    YH = 6.0; YT = YH + 23.0                                      # titles at YH; table top at YT (rotated headers above)
    nC = len(o["per_dataset_rho"]) + 1 + (1 if W else 0)            # rows of C: datasets, seven groups, whole brain
    ys = YT + RH * (n + 0.35)                                     # "Above 0" row under B
    YC = ys + RH + 8.0                                            # title of C
    YCT = YC + 19.0                                               # table top of C (rotated headers and arm names above)
    H = YCT + RH * nC + 2.0 + 2.0
    Wmm = S.WIDTH_MM - 2.0; fig_ = S.figure(H, width_mm=Wmm)        # the drawing axes spans the canvas; save adds 1 mm each side
    ax = fig_.add_axes([0, 0, 1, 1]); ax.set_xlim(0, Wmm); ax.set_ylim(H, 0); ax.axis("off")
    txt = lambda x, y, s, **k: ax.text(x, y, s, fontsize=k.pop("fs", S.PT_LABEL), **k)
    # arm headers and clusterer names (rotated), shared by A and B
    for x_of, w in ((xa, CWA), (xb, CWB)):
        for arm, cl, nm in (("u", [c for c in cls if c in UNS], "Unchanged"), ("z", [c for c in cls if c in ZS], "Z-scored")):
            j0, j1 = cls.index(cl[0]), cls.index(cl[-1])
            x0, x1 = x_of(j0), x_of(j1) + w
            ax.plot([x0 + 0.3, x1 - 0.3], [YT - 18.5, YT - 18.5], color=S.INK2, lw=0.6)
            txt((x0 + x1) / 2, YT - 19.1, nm, ha="center", va="bottom")
        for j, c in enumerate(cls):
            txt(x_of(j) + w / 2, YT - 1.0, SHORT[c], rotation=90, ha="center", va="bottom")
    # row labels and family bars
    for i, m in enumerate(order):
        y = YT + RH * (i + 0.5)
        txt(XL, y, S.LAB[m], ha="right", va="center", fontweight="bold" if m == "linear_diffusion" else "normal")
        ax.add_patch(Rectangle((XL + 0.8, y - RH / 2), 1.2, RH, color=S.FAMILY[m], lw=0))
    # A: ranks
    for i, m in enumerate(order):
        for j, c in enumerate(cls):
            r = ranks[c][m]; fc = PROB(1 - (r - 1) / max(n - 1, 1))
            ax.add_patch(Rectangle((xa(j), YT + RH * i), CWA, RH, fc=fc, ec="white", lw=0.6))
            txt(xa(j) + CWA / 2, YT + RH * (i + 0.5), str(r), ha="center", va="center", color=S.text_on(fc))
    iL = order.index("linear_diffusion")
    S.box(ax, xa(0), YT + RH * iL, xa(len(cls) - 1) + CWA - xa(0), RH)
    S.letter(fig_, 0, 0, "A"); txt(5, 0.4, "Rank by mean ARI (1 = best)", fontweight="bold", fs=S.PT_TITLE, va="top")
    # B: linear diffusion minus method
    for i, m in enumerate(order):
        for j, c in enumerate(cls):
            x, y = xb(j), YT + RH * i
            if m == "linear_diffusion":
                ax.add_patch(Rectangle((x, y), CWB, RH, fc="white", ec="white", lw=0.6))
                continue
            est, lo, hi, v = diff[(c, m)]
            fc = S.UP if v == 1 else (S.DOWN if v == -1 else UNRES)
            ax.add_patch(Rectangle((x, y), CWB, RH, fc=fc, ec="white", lw=0.6))
            txt(x + CWB / 2, y + RH / 2, f"{est:.2f}".replace("-", "−"), ha="center", va="center", color=S.text_on(fc))
    txt((xb(0) + xb(len(cls) - 1) + CWB) / 2, YT + RH * (iL + 0.5), "Reference", ha="center", va="center", color=S.INK2)
    for j, c in enumerate(cls):
        txt(xb(j) + CWB / 2, ys + RH / 2, f"{o['n_above_zero'][c]}", ha="center", va="center")
    txt(xb(len(cls) - 1) + CWB + 1.0, ys + RH / 2, f"of {len(comp)}", ha="left", va="center")
    txt(xb(0) - 1.0, ys + RH / 2, "Above 0:", ha="right", va="center")
    S.letter(fig_, XB0 - 5, 0, "B"); txt(XB0, 0.4, "Linear diffusion − method (ARI)", fontweight="bold", fs=S.PT_TITLE, va="top")
    # C: per-dataset Spearman with the benchmark order
    oc = [c for c in cls if c != "gmm_raw"]
    rows = [(DSN[d], o["per_dataset_rho"][d]) for d in o["per_dataset_rho"]] + [("Seven groups", o["rho_benchmark"])]
    if W:
        rows.append(("Whole-brain MERFISH", W["rho"]))
    S.letter(fig_, 0, YC - 4, "C"); txt(5, YC - 3.6, "Agreement with the benchmark order", fontweight="bold", fs=S.PT_TITLE, va="top")
    CWC = CWB; XC0 = 40.0
    xc = lambda j: XC0 + CWC * j + (GAP if oc[j] in ZS else 0)
    for j, c in enumerate(oc):
        txt(xc(j) + CWC / 2, YCT - 1.0, SHORT[c], rotation=90, ha="center", va="bottom")
    for arm, cl, nm in (("u", [c for c in oc if c in UNS], "Unchanged"), ("z", [c for c in oc if c in ZS], "Z-scored")):
        if cl:
            x0, x1 = xc(oc.index(cl[0])), xc(oc.index(cl[-1])) + CWC
            ax.plot([x0 + 0.3, x1 - 0.3], [YCT - 14.5, YCT - 14.5], color=S.INK2, lw=0.6)
            txt((x0 + x1) / 2, YCT - 15.1, nm, ha="center", va="bottom")
    for i, (nm, r) in enumerate(rows):
        y = YCT + RH * i + {"Seven groups": 1.0, "Whole-brain MERFISH": 2.0}.get(nm, 0.0)   # F3-5: gap above both summary rows
        txt(XC0 - 1.5, y + RH / 2, nm, ha="right", va="center", fontweight="bold" if nm == "Seven groups" else "normal")
        for j, c in enumerate(oc):
            v = r.get(c, np.nan); fc = S.SIGNED((v + 1) / 2) if np.isfinite(v) else S.NA
            ax.add_patch(Rectangle((xc(j), y), CWC, RH, fc=fc, ec="white", lw=0.6))
            txt(xc(j) + CWC / 2, y + RH / 2, "n.a." if not np.isfinite(v) else f"{v:.2f}".replace("-", "−"), ha="center", va="center", color=S.text_on(fc))
    # colour bar for C and the key for B, right of C
    from matplotlib.colorbar import ColorbarBase
    from matplotlib.colors import Normalize
    xcb = xc(len(oc) - 1) + CWC + 12.0
    cax = fig_.add_axes([xcb / Wmm, 1 - (YCT - 12.0) / H, 36 / Wmm, 2.5 / H])
    cb = ColorbarBase(cax, cmap=S.SIGNED, norm=Normalize(-1, 1), orientation="horizontal")
    cb.set_ticks([-1, 0, 1]); cb.set_ticklabels(["−1", "0", "1"]); cb.outline.set_linewidth(0.5)
    cax.tick_params(labelsize=S.PT_LABEL, length=2, width=0.5)
    txt(xcb, YCT - 15.7, "Spearman ρ (C)", va="bottom")
    txt(xcb, YCT - 1.5, "Difference in B", va="bottom")
    for k_, (fc, lab) in enumerate(((S.UP, "Interval above zero"), (S.DOWN, "Interval below zero"), (UNRES, "Unresolved"))):
        yy = YCT + 0.0 + 4.2 * k_
        ax.add_patch(Rectangle((xcb, yy), 2.5, 2.5, fc=fc, ec="#BDBDBD" if fc == UNRES else fc, lw=0.5))
        txt(xcb + 3.5, yy + 1.25, lab, va="center")
    for k_, c_ in enumerate((S.DEEP, S.STAT, S.FREE)):           # V10-F3-3: family key drawn like the B key (same swatch x, same text x)
        yy = YCT + 14.5 + 4.2 * k_
        ax.add_patch(Rectangle((xcb, yy), 2.5, 2.5, fc=c_, ec=c_, lw=0.5))
        txt(xcb + 3.5, yy + 1.25, S.FNAME[c_], va="center")
    S.save(fig_, os.path.join(FIGD, "nar_fig_recluster_v11"))


def pairs_table(o):
    """Two 4 x 4 blocks: Spearman correlation between the method orders of every pair of clusterers within each arm."""
    meths = o["methods"]; means = o["means"]
    L = [r"\begin{tabular}{lrrrrlrrrr}\toprule",
         r"\multicolumn{5}{c}{Unchanged embeddings} & \multicolumn{5}{c}{Z-scored, 20 principal components} \\",
         " & " + " & ".join(SHORT[c] for c in UNS) + " & & " + " & ".join(SHORT[c] for c in ZS) + r" \\\midrule"]
    f = lambda a, b: "--" if a == b else f"{rho(means[a], means[b], meths):.2f}".replace("-", "$-$")
    for i in range(4):
        L.append(SHORT[UNS[i]] + " & " + " & ".join(f(UNS[i], c) for c in UNS) + " & " + SHORT[ZS[i]] + " & " + " & ".join(f(ZS[i], c) for c in ZS) + r" \\")
    L.append(r"\bottomrule\end{tabular}")
    out = "\n".join(L).replace("k-means", "$k$-means").replace("GMM", "Gaussian mixture") + "\n"
    open(os.path.join(ROOT, "results", "supp", "v11_recluster_pairs.tex"), "w").write(out)
    within = {arm: [rho(means[a], means[b], meths) for k, a in enumerate(cl) for b in cl[k + 1:]] for arm, cl in (("u", UNS), ("z", ZS))}
    return {k: (min(v), max(v)) for k, v in within.items()}


if __name__ == "__main__":
    o = json.load(open(os.path.join(ROOT, "results", "v10_recluster", "summary.json")))
    cls = o["complete_arms"]; order = sorted(o["methods"], key=lambda m: -o["means"]["gmm_raw"][m])
    comp = [m for m in o["methods"] if m != "linear_diffusion"]
    diff = {tuple(k.split("|")): v for k, v in o["diff"].items()}
    fig(o, cls, order, comp, diff, o["wholebrain"])
    print("within-arm Spearman ranges", pairs_table(o), "stored", o["rho_within"])
