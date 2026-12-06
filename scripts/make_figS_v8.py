"""Supplementary Figures S1 (sensitivity), S2 (initialisation experiment) and S4 (boundary spots) of manuscript V8, rebuilt per the 5 Dec
to-do PDF (N-S1 to N-S3, FS-1 to FS-3, FS-7, G4): vector PDF at the text width, 7 pt ticks, 8 pt axis titles, V8 palette, panel letters.
Same inputs and numbers as scripts/make_figures.py (S1, S4) and scripts/paper_v2.py (S2).
python scripts/make_figS_v8.py"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [HERE, ROOT]
import figstyle_v8 as S
plt = S.plt
from matplotlib.lines import Line2D
S.setup()
R = lambda f: os.path.join(ROOT, "results", f); FIGD = os.path.join(ROOT, "docs", "figures")
out = {}

# ---------------- S1 sensitivity (linear diffusion and AnisoST on the 12 DLPFC sections)
a = pd.read_json(R("anisost_main.jsonl"), lines=True); b = pd.read_json(R("dlpfc_main.jsonl"), lines=True)
parts = [a, b] + ([pd.read_json(R("baselines.jsonl"), lines=True).drop(columns="job")] if os.path.exists(R("baselines.jsonl")) else [])
d = pd.concat(parts, ignore_index=True)
hist = d[d.method == "histar"].ARI.mean()
w = pd.read_json(R("anisost_sweep.jsonl"), lines=True)
w["param"] = w.method.str.split("=").str[0]; w["value"] = w.method.str.split("=").str[1].astype(float)
params = ["steps", "k", "n_pcs", "alpha", "q"]; default = {"steps": 10, "q": 0.5, "k": 6, "n_pcs": 30, "alpha": 0.5}
labels = {"steps": "Diffusion steps, T", "q": "Edge-scale quantile, q\n(AnisoST)", "k": "Neighbours, k", "n_pcs": "Number of PCs", "alpha": "Step size, α"}
fig, axs = plt.subplots(1, 5, figsize=(S.WIDTH, 5.0 * S.CM), sharey=True, gridspec_kw=dict(left=0.075, right=0.975, bottom=0.30, top=0.88, wspace=0.18))
for i, (ax, p) in enumerate(zip(axs, params)):
    g = w[w.param == p].groupby("value").ARI.mean()
    ax.axhline(hist, color=S.DEEP, lw=1, ls="--")
    ax.plot(g.index, g.values, color=S.FREE, lw=1.5, marker="o", ms=3.5)
    ax.plot([default[p]], [g.loc[default[p]]], "o", ms=6, mfc="white", mec=S.FREE, mew=1.2, zorder=3)
    ax.set_xlabel(labels[p], labelpad=2)
    if p == "steps":
        ax.set_xscale("log"); ax.minorticks_off(); ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True)
    S.letter(fig, ax.get_position().x0 - (0.07 if i == 0 else 0.015), 0.995, "ABCDE"[i])
axs[0].set_ylabel("Mean ARI, DLPFC"); axs[0].set_ylim(0.38, 0.6)
axs[0].text(2.1, hist + 0.006, "HiSTaR", color=S.DEEP, fontsize=7)
fig.legend(handles=[Line2D([], [], color=S.FREE, marker="o", ms=3.5, lw=1.5, label="Linear diffusion (A–D), AnisoST (E)"),
                    Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec=S.FREE, label="default setting"),
                    Line2D([], [], color=S.DEEP, ls="--", lw=1, label="HiSTaR mean")], loc="lower center", ncol=3, frameon=False, fontsize=7,
           bbox_to_anchor=(0.5, -0.01))
fig.savefig(os.path.join(FIGD, "nar_figS1_sensitivity_v8.pdf")); fig.savefig(os.path.join(FIGD, "nar_figS1_sensitivity_v8.png")); plt.close(fig)

# ---------------- S2 initialisation experiment (HiSTaR, GraphST, AnisoST; DLPFC, STARmap, MERFISH)
L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
DS0 = ["dlpfc", "starmap", "merfish"]; DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH"}
STAR = {"20180417_BZ5_control": "BZ5", "20180419_BZ9_control": "BZ9", "20180424_BZ14_control": "BZ14"}
slices = {ds: sorted({str(r["slice"]) for r in L if r.get("dataset", "dlpfc") == ds}, key=lambda s: -float(s) if ds == "merfish" else s) for ds in DS0}
M = pd.concat([pd.read_csv(f) for f in glob.glob(R("mclust_lottery_*.csv"))]); M["slice"] = M["slice"].astype(str)
base = M[M.kind == "base"].reset_index(drop=True)
methods = ["histar", "graphst", "anisost"]; MN = {"histar": "HiSTaR", "graphst": "GraphST", "anisost": "AnisoST"}
fig, axs = plt.subplots(3, 3, figsize=(S.WIDTH, 13.0 * S.CM), sharey=True, squeeze=False,
                        gridspec_kw={"width_ratios": [len(slices[x]) + 1 for x in DS0], "left": 0.08, "right": 0.99, "bottom": 0.12, "top": 0.90,
                                     "hspace": 0.18, "wspace": 0.06})
for i, m in enumerate(methods):
    for jx, ds in enumerate(DS0):
        ax = axs[i, jx]
        for r in L:
            if r["method"] != m or r.get("dataset", "dlpfc") != ds: continue
            k = slices[ds].index(str(r["slice"])); v = [f["ARI"] for f in r["fits"]]
            ax.plot([k, k], [min(v), max(v)], color=S.GRID, lw=4.5, solid_capstyle="round", zorder=1)
            ax.scatter(np.full(len(v), k), v, s=5, color="#8A8A8A", zorder=2, linewidths=0)
            ax.scatter(k, r["ARI_bestll"], s=22, color=S.HIGHLIGHT, marker="D", edgecolor="white", lw=0.6, zorder=3)
            q = base[(base.dataset == ds) & (base.method == m) & (base.slice == str(r["slice"]))]
            if len(q): ax.scatter(k, q.ARI.iloc[0], s=26, facecolor="none", edgecolor=S.INK, lw=1.0, zorder=4)
        tl = [STAR.get(s, s).replace("-", "−") for s in slices[ds]]
        ax.set_xticks(range(len(slices[ds])), tl if i == 2 else [], rotation=45 if ds == "dlpfc" else 0, ha="right" if ds == "dlpfc" else "center", fontsize=7)
        ax.set_xlim(-0.7, len(slices[ds]) - 0.3); ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True)
        if i == 0: ax.set_title(DSN[ds], fontsize=9)
        if jx == 0: ax.set_ylabel(f"{MN[m]}, ARI")
        if i == 2: ax.set_xlabel({"dlpfc": "Section", "starmap": "Section", "merfish": "Bregma (mm)"}[ds], labelpad=2)
    S.letter(fig, 0.003, axs[i, 0].get_position().y1 + 0.02, "ABC"[i])
fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#8A8A8A", ms=3, label="Single-start Gaussian mixture (20 per section)"),
                    Line2D([], [], marker="D", ls="", color=S.HIGHLIGHT, ms=4.5, label="Best log-likelihood of the 20"),
                    Line2D([], [], marker="o", ls="", mfc="none", mec=S.INK, ms=5, label="R mclust EEE (default)")],
           ncol=3, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.0), fontsize=7)
fig.savefig(os.path.join(FIGD, "nar_figS2_lottery_v8.pdf")); fig.savefig(os.path.join(FIGD, "nar_figS2_lottery_v8.png")); plt.close(fig)

# ---------------- S4 boundary vs interior (12 DLPFC sections)
bd = pd.read_json(R("anisost_boundary.jsonl"), lines=True)
g = bd.groupby(["slice", "diffusion"])[["acc_boundary", "acc_interior"]].mean().unstack()
fig, axs = plt.subplots(1, 2, figsize=(11.0 * S.CM, 6.4 * S.CM), sharey=True, gridspec_kw=dict(left=0.14, right=0.98, bottom=0.12, top=0.80, wspace=0.12))
for k, (ax, col, t) in enumerate([(axs[0], "acc_boundary", "Boundary spots"), (axs[1], "acc_interior", "Interior spots")]):
    for s in g.index:
        ax.plot([0, 1], [g.loc[s, (col, "linear")], g.loc[s, (col, "anisotropic")]], color=S.FREE_TINT, lw=0.8, zorder=1)
    ax.scatter(np.zeros(len(g)), g[(col, "linear")], color=S.FREE, s=14, zorder=3)
    ax.scatter(np.ones(len(g)), g[(col, "anisotropic")], facecolor="white", edgecolor=S.FREE, lw=1.0, s=14, zorder=3)
    diff = g[(col, "anisotropic")] - g[(col, "linear")]
    pv = wilcoxon(diff, method="exact").pvalue
    out[col] = dict(delta=float(diff.mean()), p_exact=float(pv), n=int(len(diff)))
    ax.set_title(f"{t}\nAnisoST − linear: {diff.mean():+.3f}, P = {pv:.3f}".replace("-", "−").replace("− linear", "− linear"), fontsize=8, fontweight="normal")
    ax.set_xticks([0, 1], ["Linear\ndiffusion", "AnisoST"]); ax.set_xlim(-0.35, 1.35)
    ax.grid(axis="y", color=S.GRID, lw=0.25); ax.set_axisbelow(True)
    S.letter(fig, ax.get_position().x0 - (0.12 if k == 0 else 0.03), 0.995, "AB"[k])
axs[0].set_ylabel("Accuracy (Hungarian-matched)")
out["frac_boundary"] = float(bd.groupby("slice").frac_boundary.first().mean())
fig.savefig(os.path.join(FIGD, "nar_figS4_boundary_v8.pdf")); fig.savefig(os.path.join(FIGD, "nar_figS4_boundary_v8.png")); plt.close(fig)
json.dump(out, open(R("v8_figS_numbers.json"), "w"), indent=1); print(out)
