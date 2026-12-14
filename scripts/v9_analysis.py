"""Analysis of the V9 experiments (docs/plans/plan_v9_recluster_starts_depth.md).
  B1  results/v9_b1/{python_clusterers,mclust}.jsonl -> results/v9_b1/summary.json, results/supp/v9_b1_recluster.tex, docs/figures/nar_fig_recluster_v9.pdf (main Figure 3)
  B4a results/v9_b4a/starts.jsonl                   -> results/v9_b4a/summary.json, results/supp/v9_b4a_protocol.tex
  B2  results/v9_b2/depth.jsonl                     -> results/v9_b2/summary.json, results/supp/v9_b2_depth.tex, docs/figures/nar_figS_depth_v9.pdf
and the macros in results/v9_numbers_extra.json (read by scripts/v9_numbers.py).   python scripts/v9_analysis.py"""
import json, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
R = lambda *p: os.path.join(ROOT, "results", *p)
NAME = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "graphst": "GraphST", "stagate": "STAGATE",
        "sedr": "SEDR", "spaceflow": "SpaceFlow", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST",
        "banksy_l0.2": "BANKSY ($\\lambda=0.2$)", "banksy_l0.8": "BANKSY ($\\lambda=0.8$)", "nichepca": "NichePCA"}
PLAIN = {k: v.replace("($\\lambda=0.2$)", "λ = 0.2").replace("($\\lambda=0.8$)", "λ = 0.8") for k, v in NAME.items()}
CL = [("gmm_raw", "Gaussian mixture, raw (benchmark)"), ("gmm_z", "Gaussian mixture, z-scored"), ("kmeans", "$k$-means"), ("leiden", "Leiden to $K$"),
      ("mclust", "R mclust (all observations)")]
CLP = {"gmm_raw": "Benchmark GMM", "gmm_z": "GMM, z-scored", "kmeans": "k-means", "leiden": "Leiden", "mclust": "R mclust"}
DONOR = {**{s: "Br5292" for s in ("151507", "151508", "151509", "151510")}, **{s: "Br5595" for s in ("151669", "151670", "151671", "151672")},
         **{s: "Br8100" for s in ("151673", "151674", "151675", "151676")}}
grp = lambda ds, sec: DONOR[sec] if ds == "dlpfc" else ds
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast cancer", "stereo": "Stereo-seq"}
M = {}
f3 = lambda x: f"{x:.3f}"; s3 = lambda x: f"{x:+.3f}".replace("-", "$-$"); f2 = lambda x: f"{x:.2f}"


def group_mean(df, col="ARI"):
    """equal-weight mean over groups of the mean over sections (sections already averaged over anything else)."""
    g = df.groupby(["group", "section"])[col].mean().groupby("group").mean()
    return float(g.mean()), int(len(g))


def boot_diff(d, n=5000, seed=0):
    """d: DataFrame(group, section, diff); hierarchical bootstrap (groups, then sections within groups); equal-weight mean of group means."""
    rng = np.random.default_rng(seed); by = {g: v["diff"].to_numpy() for g, v in d.groupby("group")}; gs = list(by)
    est = np.mean([v.mean() for v in by.values()]); out = np.empty(n)
    for b in range(n):
        out[b] = np.mean([by[g][rng.integers(0, len(by[g]), len(by[g]))].mean() for g in rng.choice(gs, len(gs))])
    return float(est), float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


# ------------------------------------------------------------------ B1
PRIMARY = ["gmm_raw", "gmm_z", "kmeans50", "leiden", "mclust"]          # plan amendment 1: k-means with 50 starts is the primary k-means
CLN = {"gmm_raw": "Gaussian mixture, benchmark", "gmm_z": "Gaussian mixture, z-scored", "kmeans50": "$k$-means, 50 starts", "kmeans": "$k$-means, 20 starts",
       "leiden": "Leiden at $K$", "mclust": "R mclust"}
CLP.update({"kmeans50": "k-means", "kmeans": "k-means (20)"})
VSYM = {1: "+", -1: "$-$", 0: "u"}


def _load_b1():
    rows = [json.loads(l) for l in open(R("v9_b1", "python_clusterers.jsonl"))]
    for f in ("kmeans50.jsonl", "mclust.jsonl"):
        if os.path.exists(R("v9_b1", f)):
            rows += [x for x in (json.loads(l) for l in open(R("v9_b1", f))) if x.get("status", "ok") == "ok" and x.get("ARI") is not None]
    df = pd.DataFrame(rows); df["group"] = [grp(d, s) for d, s in zip(df.dataset, df.section)]
    return df


def verdicts(complete, cls, meths):
    diff = {}
    for c in cls:
        cc = complete[c].reset_index()
        lin = cc[cc.method == "linear_diffusion"].set_index(["group", "section"])[c]
        for m in meths:
            if m == "linear_diffusion":
                continue
            o = cc[cc.method == m].set_index(["group", "section"])[c]; d = (lin - o).dropna().reset_index()
            d.columns = ["group", "section", "diff"]; est, lo, hi = boot_diff(d)
            diff[(c, m)] = (est, lo, hi, 1 if lo > 0 else (-1 if hi < 0 else 0))
    return diff


def b1():
    df = _load_b1()
    emb = json.load(open(R("v9_b1", "embeddings.json"))); n_emb = len(emb)
    have = set(df.clusterer)
    cls = [c for c in PRIMARY if c in have]
    if "kmeans50" not in have and "kmeans" in have:          # interim: 50-start k-means not yet run
        cls.insert(2, "kmeans")
    piv = df.pivot_table(index=["dataset", "section", "group", "method"], columns="clusterer", values="ARI")
    complete = piv.dropna(subset=cls)
    meths = sorted(set(complete.index.get_level_values("method")))
    means = {c: {m: group_mean(complete[c].xs(m, level="method").reset_index().rename(columns={c: "ARI"}))[0] for m in meths} for c in cls}
    ranks = {c: pd.Series(means[c]).rank(ascending=False, method="min").astype(int).to_dict() for c in cls}
    rho = {f"{a}|{b}": float(spearmanr([means[a][m] for m in meths], [means[b][m] for m in meths])[0]) for i, a in enumerate(cls) for b in cls[i + 1:]}
    top = {c: max(means[c], key=means[c].get) for c in cls}
    shift = {m: max(ranks[c][m] for c in cls) - min(ranks[c][m] for c in cls) for m in meths}
    # check: 20-start against 50-start k-means
    km_check = None
    if "kmeans50" in cls and "kmeans" in piv.columns:
        both = piv.dropna(subset=["kmeans", "kmeans50"])
        km_check = dict(n=int(len(both)), mean_abs=float((both.kmeans50 - both.kmeans).abs().mean()), max_abs=float((both.kmeans50 - both.kmeans).abs().max()))
    # per dataset: Spearman of the method means (sections averaged) with the benchmark order, and the rank of linear diffusion
    per_ds, ld_rank_ds = {}, {}
    for ds in DSN:
        if ds not in set(complete.index.get_level_values("dataset")):
            continue
        sub = complete.xs(ds, level="dataset")
        mm = {c: sub[c].groupby(level="method").mean() for c in cls}
        mi = [m for m in meths if m in mm["gmm_raw"].index]
        if len(mi) < 3:
            continue
        per_ds[ds] = {c: float(spearmanr(mm["gmm_raw"][mi], mm[c][mi])[0]) for c in cls if c != "gmm_raw"}
        ld_rank_ds[ds] = {c: int(mm[c][mi].rank(ascending=False, method="min")["linear_diffusion"]) for c in cls}
    diff = verdicts(complete, cls, meths)
    above = {c: sum(diff[(c, m)][3] == 1 for m in meths if m != "linear_diffusion") for c in cls}
    below = {c: sum(diff[(c, m)][3] == -1 for m in meths if m != "linear_diffusion") for c in cls}
    changed = {c: sorted(m for m in meths if m != "linear_diffusion" and diff[(c, m)][3] != diff[("gmm_raw", m)][3]) for c in cls if c != "gmm_raw"}
    # reproduction check: regenerated matched ARI vs archived seed-0 records
    arch = {}
    for f in ("benchmark_runs.jsonl", "benchmark_runs_bigmem.jsonl"):
        if os.path.exists(R(f)):
            for l in open(R(f)):
                x = json.loads(l)
                if x.get("status") == "ok" and x.get("seed") == 0 and "metrics_matched" in x:
                    arch[(x["dataset"], x["section"], x["method"])] = x["metrics_matched"]["ARI"]
    rep = [(arch[k], v) for k, v in complete["gmm_raw"].droplevel("group").items() if k in arch]
    rep_d = np.array([b - a for a, b in rep]) if rep else np.array([np.nan])
    lmis = df[(df.clusterer == "leiden") & (df.k_found != df.K)]
    out = dict(n_embeddings=n_emb, n_complete=int(len(complete)), methods=meths, clusterers=cls, means=means, ranks=ranks, spearman=rho, top=top,
               rank_shift=shift, per_dataset_rho=per_ds, ld_rank_per_dataset=ld_rank_ds, kmeans20_vs_50=km_check,
               diff={f"{c}|{m}": v for (c, m), v in diff.items()}, n_above_zero=above, n_below_zero=below, verdict_changed=changed,
               leiden_k_mismatch=lmis[["dataset", "section", "method", "K", "k_found"]].to_dict("records"),
               reproduction=dict(n=len(rep), mean_abs=float(np.mean(np.abs(rep_d))), max_abs=float(np.max(np.abs(rep_d))),
                                 r=float(np.corrcoef(*zip(*rep))[0, 1]) if len(rep) > 2 else None))
    json.dump(out, open(R("v9_b1", "summary.json"), "w"), indent=1)
    order = sorted(meths, key=lambda m: -means["gmm_raw"][m])
    # table 1: mean ARI and rank per clusterer, with the verdict of linear diffusion against each method
    with open(R("supp", "v9_b1_recluster.tex"), "w") as fh:
        fh.write("\\begin{tabular}{l" + "rrc" * len(cls) + "r}\\toprule\n& " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{CLN[c]}}}" for c in cls)
                 + " & \\\\\nMethod & " + " & ".join("ARI & rank & LD" for _ in cls) + " & \\shortstack{Rank\\\\shift} \\\\\\midrule\n")
        for m in order:
            fh.write(f"{NAME[m]} & " + " & ".join(f"{f3(means[c][m])} & {ranks[c][m]} & {'--' if m == 'linear_diffusion' else VSYM[diff[(c, m)][3]]}" for c in cls)
                     + f" & {shift[m]} \\\\\n")
        fh.write("\\midrule\\emph{Spearman with benchmark order} & " + " & ".join(
            ("\\multicolumn{3}{c}{--}" if c == "gmm_raw" else f"\\multicolumn{{3}}{{c}}{{{f2(rho['gmm_raw|' + c])}}}") for c in cls) + " & \\\\\n")
        fh.write("\\emph{Linear diffusion higher (+)} & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{above[c]} of {len(meths) - 1}}}" for c in cls) + " & \\\\\n")
        fh.write("\\emph{Comparator higher ($-$)} & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{below[c]} of {len(meths) - 1}}}" for c in cls) + " & \\\\\n\\bottomrule\\end{tabular}\n")
    # table 2: per dataset Spearman with the benchmark order and rank of linear diffusion
    with open(R("supp", "v9_b1_perdataset.tex"), "w") as fh:
        oc = [c for c in cls if c != "gmm_raw"]
        fh.write("\\begin{tabular}{l" + "r" * len(oc) + "|" + "r" * len(cls) + "}\\toprule\n& \\multicolumn{" + str(len(oc)) + "}{c|}{Spearman with benchmark order} & \\multicolumn{"
                 + str(len(cls)) + "}{c}{Rank of linear diffusion} \\\\\nDataset & " + " & ".join(CLP[c] for c in oc) + " & " + " & ".join(CLP[c] for c in cls) + " \\\\\\midrule\n")
        for ds in per_ds:
            fh.write(f"{DSN[ds]} & " + " & ".join(f2(per_ds[ds][c]) for c in oc) + " & " + " & ".join(str(ld_rank_ds[ds][c]) for c in cls) + " \\\\\n")
        fh.write("\\midrule\\emph{Seven groups} & " + " & ".join(f2(rho['gmm_raw|' + c]) for c in oc) + " & " + " & ".join(str(ranks[c]["linear_diffusion"]) for c in cls) + " \\\\\n")
        wb = b1_wholebrain()
        if wb:
            fh.write("Whole-brain MERFISH & " + " & ".join(f2(wb["rho"][c]) if c in wb["rho"] else "--" for c in oc) + " & "
                     + " & ".join(str(wb["ld_rank"][c]) if c in wb["ld_rank"] else "--" for c in cls) + " \\\\\n")
        fh.write("\\bottomrule\\end{tabular}\n")
    fig_b1(order, cls, means, ranks, per_ds, diff, meths, wb)
    oth = [c for c in cls if c != "gmm_raw"]
    rds = [v for d in per_ds.values() for v in d.values()]
    M.update(vwBoneN=str(len(complete)), vwBoneNemb=str(n_emb), vwBoneNmeth=str(len(meths)), vwBoneNcomp=str(len(meths) - 1),
             vwBoneRhoMin=f2(min(rho[f"gmm_raw|{c}"] for c in oth)), vwBoneRhoMax=f2(max(rho[f"gmm_raw|{c}"] for c in oth)),
             vwBoneRhoDsMin=f2(min(rds)), vwBoneRhoDsMax=f2(max(rds)), vwBoneNRhoDsBelowHalf=str(sum(v < 0.5 for v in rds)), vwBoneNRhoDs=str(len(rds)),
             vwBoneMaxShift=str(max(shift.values())), vwBoneNShiftThree=str(sum(v >= 3 for v in shift.values())),
             vwBoneRepMeanAbs=f3(out["reproduction"]["mean_abs"]), vwBoneRepN=str(out["reproduction"]["n"]),
             vwBoneLeidenMis=str(len(lmis)), vwBoneLeidenMisMeth=", ".join(sorted({PLAIN[m] for m in lmis.method})) or "none",
             vwBoneLdRankMin=str(min(ranks[c]["linear_diffusion"] for c in cls)), vwBoneLdRankMax=str(max(ranks[c]["linear_diffusion"] for c in cls)))
    if km_check:
        M.update(vwBoneKmTwentyFiftyMean=f3(km_check["mean_abs"]), vwBoneKmTwentyFiftyMax=f3(km_check["max_abs"]))
    for c in cls:
        k = {"gmm_raw": "Raw", "gmm_z": "Z", "kmeans": "Km", "kmeans50": "Km", "leiden": "Leiden", "mclust": "Mclust"}[c]
        M[f"vwBoneRankLin{k}"] = str(ranks[c]["linear_diffusion"]); M[f"vwBoneRankPca{k}"] = str(ranks[c]["pca_gmm"])
        M[f"vwBoneTop{k}"] = PLAIN[top[c]].replace("λ = ", "$\\lambda=$"); M[f"vwBoneAbove{k}"] = str(above[c]); M[f"vwBoneBelow{k}"] = str(below[c])
        M[f"vwBoneMean{k}"] = f3(np.mean(list(means[c].values())))
        if c != "gmm_raw":
            M[f"vwBoneRho{k}"] = f2(rho[f"gmm_raw|{c}"]); M[f"vwBoneChanged{k}"] = str(len(changed[c]))
            M[f"vwBoneChangedList{k}"] = ", ".join(PLAIN[m].replace("λ = ", "$\\lambda=$") for m in changed[c]) or "none"
    return out


def b1_wholebrain():
    """Whole-brain MERFISH (three sections, one group): descriptive; mean over sections per method under each clusterer."""
    rows = []
    for f in ("wb_python.jsonl", "wb_mclust.jsonl"):
        if os.path.exists(R("v9_b1", f)):
            rows += [x for x in (json.loads(l) for l in open(R("v9_b1", f))) if x.get("status", "ok") == "ok" and x.get("ARI") is not None]
    if not rows:
        return None
    df = pd.DataFrame(rows)
    cls = [c for c in PRIMARY if c in set(df.clusterer)]
    piv = df.pivot_table(index=["section", "method"], columns="clusterer", values="ARI").dropna(subset=cls)
    mean = piv.groupby(level="method").mean()
    mean = mean[mean.index.isin(piv.index.get_level_values("method"))]
    nsec = piv.groupby(level="method").size()
    mean = mean[nsec == nsec.max()]                     # methods with every section
    rk = mean.rank(ascending=False, method="min")
    out = dict(n_sections=int(nsec.max()), methods=list(mean.index), clusterers=cls, means=mean.to_dict(), ranks=rk.astype(int).to_dict(),
               rho={c: float(spearmanr(mean["gmm_raw"], mean[c])[0]) for c in cls if c != "gmm_raw"},
               ld_rank={c: int(rk.loc["linear_diffusion", c]) for c in cls} if "linear_diffusion" in rk.index else {},
               top={c: mean[c].idxmax() for c in cls})
    json.dump(out, open(R("v9_b1", "summary_wholebrain.json"), "w"), indent=1)
    with open(R("supp", "v9_b1_wholebrain.tex"), "w") as fh:
        fh.write("\\begin{tabular}{l" + "rr" * len(cls) + "}\\toprule\n& " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{CLN[c]}}}" for c in cls)
                 + " \\\\\nMethod & " + " & ".join("ARI & rank" for _ in cls) + " \\\\\\midrule\n")
        for m in mean.sort_values("gmm_raw", ascending=False).index:
            fh.write(f"{NAME[m]} & " + " & ".join(f"{f3(mean.loc[m, c])} & {int(rk.loc[m, c])}" for c in cls) + " \\\\\n")
        fh.write("\\midrule\\emph{Spearman with benchmark order} & " + " & ".join("\\multicolumn{2}{c}{--}" if c == "gmm_raw" else f"\\multicolumn{{2}}{{c}}{{{f2(out['rho'][c])}}}" for c in cls)
                 + " \\\\\n\\bottomrule\\end{tabular}\n")
    M.update(vwWbN=str(len(mean)), vwWbNsec=str(out["n_sections"]))
    for c in cls:
        k = {"gmm_raw": "Raw", "gmm_z": "Z", "kmeans50": "Km", "leiden": "Leiden", "mclust": "Mclust"}[c]
        if out["ld_rank"]:
            M[f"vwWbRankLin{k}"] = str(out["ld_rank"][c])
        M[f"vwWbTop{k}"] = PLAIN[out["top"][c]].replace("λ = ", "$\\lambda=$")
        if c != "gmm_raw":
            M[f"vwWbRho{k}"] = f2(out["rho"][c])
    return out


def _ink(fc):
    """black or white, whichever has the higher WCAG contrast on the cell colour."""
    import matplotlib.colors as mc
    lum = lambda c: 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]
    r = [x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in mc.to_rgb(fc)]; L = lum(r)
    return "white" if (1.05 / (L + 0.05)) > ((L + 0.05) / 0.05) else "black"


def fig_b1(order, cls, means, ranks, per_ds, diff, meths, wb):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle
    import figstyle_v9 as S; S.setup()
    n = len(order); W = 185.0; CW, RH = 10.0, 4.8
    comp = [m for m in order if m != "linear_diffusion"]; oc = [c for c in cls if c != "gmm_raw"]
    rows = [(DSN[d], per_ds[d]) for d in per_ds] + ([("Whole-brain MERFISH", wb["rho"])] if wb else [])
    yB = 9; yC = yB + RH * len(comp) + 36; H = max(yC + RH * len(rows) + 16, 128)
    fig = S.figure(H)
    ax_mm = lambda x, y, w, h: fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])
    title = lambda x, y, t: fig.text((x) / W, 1 - (y + 0.4) / H, t, fontsize=S.PT_TITLE, fontweight="bold", ha="left", va="top")
    # A: rank of each method under each clusterer
    ax = ax_mm(31, 9, 52, H - 9 - 26); x = np.arange(len(cls))
    for m in order:
        y = [ranks[c][m] for c in cls]; col = S.FAMILY.get(m, S.INK2); hl = m in ("linear_diffusion", "pca_gmm")
        ax.plot(x, y, "-", color=col, lw=1.8 if hl else 0.8, alpha=1 if hl else 0.7, zorder=3 if hl else 2, solid_capstyle="round")
        ax.scatter(x, y, s=14 if hl else 8, color=col, zorder=4, lw=0)
        ax.text(-0.15, y[0], S.LAB[m], ha="right", va="center", fontsize=S.PT_LABEL, fontweight="bold" if hl else "normal")
        ax.text(len(cls) - 1 + 0.15, y[-1], str(ranks[cls[-1]][m]), ha="left", va="center", fontsize=S.PT_LABEL, color=S.INK2)
    ax.set_xticks(x); ax.set_xticklabels([CLP[c] for c in cls], rotation=35, ha="right", rotation_mode="anchor")
    ax.set_ylim(n + 0.6, 0.4); ax.set_yticks([]); ax.set_xlim(-0.25, len(cls) - 1 + 0.45)
    for s_ in ("left", "right", "top"):
        ax.spines[s_].set_visible(False)
    S.letter(fig, 1, 1, "A"); title(6, 1, "Rank by mean ARI (seven groups)")
    # B: linear diffusion minus each method, per clusterer
    bx = ax_mm(124, yB, CW * len(cls), RH * len(comp))
    for i, m in enumerate(comp):
        for j, c in enumerate(cls):
            est, lo, hi, v = diff[(c, m)]
            fc = S.UP if v == 1 else (S.DOWN if v == -1 else S.NONE)
            bx.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=fc, ec="white", lw=0.8))
            bx.text(j, i, f"{est:+.2f}".replace("-", "−"), ha="center", va="center", fontsize=S.PT_LABEL, color=_ink(fc))
    bx.set_xlim(-0.5, len(cls) - 0.5); bx.set_ylim(len(comp) - 0.5, -0.5)
    bx.set_yticks(range(len(comp))); bx.set_yticklabels([S.LAB[m] for m in comp]); bx.tick_params(length=0)
    bx.set_xticks(range(len(cls))); bx.set_xticklabels([CLP[c] for c in cls], rotation=35, ha="right", rotation_mode="anchor")
    for s_ in bx.spines.values():
        s_.set_visible(False)
    S.letter(fig, 92, 1, "B"); title(97, 1, "Linear diffusion − method (ARI)")
    fig.legend([Patch(fc=S.UP), Patch(fc=S.DOWN), Patch(fc=S.NONE, ec=S.GRID)], ["Interval above 0", "Interval below 0", "Unresolved"],
               loc="upper left", bbox_to_anchor=(97 / W, 1 - (yC - 15) / H), ncol=3, fontsize=S.PT_LABEL, handlelength=1.2, columnspacing=1.0, borderaxespad=0)
    # C: per-dataset Spearman with the benchmark order
    cx = ax_mm(124 + CW * (len(cls) - len(oc)), yC, CW * len(oc), RH * len(rows))
    for i, (nm, r) in enumerate(rows):
        for j, c in enumerate(oc):
            v = r.get(c, np.nan); fc = S.SIGNED((v + 1) / 2) if np.isfinite(v) else S.NA
            cx.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=fc, ec="white", lw=0.8))
            cx.text(j, i, "n.a." if not np.isfinite(v) else f"{v:.2f}".replace("-", "−"), ha="center", va="center", fontsize=S.PT_LABEL, color=_ink(fc))
    cx.set_xlim(-0.5, len(oc) - 0.5); cx.set_ylim(len(rows) - 0.5, -0.5)
    cx.set_yticks(range(len(rows))); cx.set_yticklabels([r[0] for r in rows]); cx.tick_params(length=0)
    cx.set_xticks(range(len(oc))); cx.set_xticklabels([CLP[c] for c in oc], rotation=35, ha="right", rotation_mode="anchor")
    for s_ in cx.spines.values():
        s_.set_visible(False)
    S.letter(fig, 92, yC - 7, "C"); title(97, yC - 7, "Spearman correlation with the benchmark order")
    S.family_key(fig, 1, H - 5, ncol=3)
    S.save(fig, os.path.join(ROOT, "docs", "figures", "nar_fig_recluster_v9"))


# ------------------------------------------------------------------ B4a
REF = dict(single=0.045, mclust=0.031, between=0.013)   # V8 main text: SD over single starts, over R mclust seeds (default start), between training seeds


def b4a():
    rows = [json.loads(l) for l in open(R("v9_b4a", "starts.jsonl"))]
    rng = np.random.default_rng(0); res = []
    for r in rows:
        a, ll = np.array(r["ari"]), np.array(r["loglik"])
        rand = [a[idx][np.argmax(ll[idx])] for idx in (rng.choice(len(a), 20, replace=False) for _ in range(50))]   # primary: 50 random sets of 20
        disj = [a[i * 20:(i + 1) * 20][np.argmax(ll[i * 20:(i + 1) * 20])] for i in range(len(a) // 20)]           # check: 10 disjoint sets
        res.append(dict(dataset=r["dataset"], section=r["section"], method=r["method"], group=grp(r["dataset"], r["section"]),
                        single_sd=float(a.std(ddof=1)), single_mean=float(a.mean()), proto_sd=float(np.std(rand, ddof=1)), proto_range=float(np.ptp(rand)),
                        proto_mean=float(np.mean(rand)), proto_sd_disjoint=float(np.std(disj, ddof=1)), best200=float(a[np.argmax(ll)]),
                        n_converged=r["n_converged"]))
    d = pd.DataFrame(res)
    summ = dict(n=len(d), reference=REF, mean_single_sd=float(d.single_sd.mean()), mean_proto_sd=float(d.proto_sd.mean()),
                median_proto_sd=float(d.proto_sd.median()), mean_proto_sd_disjoint=float(d.proto_sd_disjoint.mean()),
                mean_proto_range=float(d.proto_range.mean()), n_proto_sd_above_between=int((d.proto_sd > REF["between"]).sum()),
                n_proto_sd_above_003=int((d.proto_sd > 0.03).sum()), max_proto_sd=float(d.proto_sd.max()),
                above_003=d[d.proto_sd > 0.03][["dataset", "section", "method", "proto_sd", "proto_range"]].to_dict("records"),
                best200_minus_proto=float((d.best200 - d.proto_mean).mean()), proto_minus_single=float((d.proto_mean - d.single_mean).mean()),
                per_method=d.groupby("method")[["single_sd", "proto_sd", "proto_sd_disjoint", "proto_range"]].mean().to_dict("index"),
                per_dataset=d.groupby("dataset")[["single_sd", "proto_sd", "proto_range"]].mean().to_dict("index"),
                n_converged_min=int(d.n_converged.min()))
    json.dump(summ, open(R("v9_b4a", "summary.json"), "w"), indent=1)
    with open(R("supp", "v9_b4a_protocol.tex"), "w") as fh:
        fh.write("\\begin{tabular}{lrrrrrr}\\toprule\nMethod & Embeddings & \\shortstack{SD, single\\\\start (200)} & \\shortstack{SD, best of 20\\\\(50 random sets)} & "
                 "\\shortstack{Range, best of 20\\\\(50 random sets)} & \\shortstack{SD, best of 20\\\\(10 disjoint sets)} & \\shortstack{Embeddings with\\\\best-of-20 SD $>$ 0.013} \\\\\\midrule\n")
        for m, g in sorted(d.groupby("method"), key=lambda t: -t[1].proto_sd.mean()):
            fh.write(f"{NAME[m]} & {len(g)} & {f3(g.single_sd.mean())} & {f3(g.proto_sd.mean())} & {f3(g.proto_range.mean())} & {f3(g.proto_sd_disjoint.mean())} & "
                     f"{int((g.proto_sd > REF['between']).sum())} \\\\\n")
        fh.write("\\midrule\n")
        for ds, g in d.groupby("dataset", sort=False):
            fh.write(f"\\emph{{{DSN[ds]}}} & {len(g)} & {f3(g.single_sd.mean())} & {f3(g.proto_sd.mean())} & {f3(g.proto_range.mean())} & {f3(g.proto_sd_disjoint.mean())} & "
                     f"{int((g.proto_sd > REF['between']).sum())} \\\\\n")
        fh.write(f"\\midrule\\emph{{All}} & {len(d)} & {f3(d.single_sd.mean())} & {f3(d.proto_sd.mean())} & {f3(d.proto_range.mean())} & {f3(d.proto_sd_disjoint.mean())} & "
                 f"{int((d.proto_sd > REF['between']).sum())} \\\\\n\\midrule\n\\multicolumn{{7}}{{l}}{{For comparison (Supplementary Tables~\\STinitstarts{{}} and~\\STmclust): SD over single starts {REF['single']:.3f}; over ten R mclust seeds "
                 f"{REF['mclust']:.3f}; between training seeds {REF['between']:.3f}.}} \\\\\n\\bottomrule\\end{{tabular}}\n")
    M.update(vwFourN=str(len(d)), vwFourSingleSd=f3(summ["mean_single_sd"]), vwFourProtoSd=f3(summ["mean_proto_sd"]), vwFourProtoSdMed=f3(summ["median_proto_sd"]),
             vwFourProtoSdDisj=f3(summ["mean_proto_sd_disjoint"]), vwFourProtoRange=f3(summ["mean_proto_range"]),
             vwFourNAboveBetween=str(summ["n_proto_sd_above_between"]), vwFourNAbove=str(summ["n_proto_sd_above_003"]), vwFourBestGain=s3(summ["best200_minus_proto"]),
             vwFourMaxSd=f3(d.proto_sd.max()), vwFourMaxSdWhat=f"{NAME[d.loc[d.proto_sd.idxmax(), 'method']]} on {DSN[d.loc[d.proto_sd.idxmax(), 'dataset']]}")
    return summ


# ------------------------------------------------------------------ B2
REAL_GAIN = None


def b2():
    d = pd.DataFrame([json.loads(l) for l in open(R("v9_b2", "depth.jsonl"))]); d["target"] = d["target"].fillna(0).astype(int)
    p = d.pivot_table(index=["dataset", "section", "target", "thin_seed"], columns="method", values=["ARI", "median_counts"]).reset_index()
    p.columns = ["_".join([c for c in col if c]) for col in p.columns]
    p["gain"] = p["ARI_linear_diffusion"] - p["ARI_pca_gmm"]
    g = p.groupby(["dataset", "section", "target"]).agg(gain=("gain", "mean"), gain_sd=("gain", "std"), lin=("ARI_linear_diffusion", "mean"),
                                                         pca=("ARI_pca_gmm", "mean"), med=("median_counts_linear_diffusion", "mean"), n=("gain", "size")).reset_index()
    secs = list(dict.fromkeys(zip(g.dataset, g.section)))
    verdict = {}
    for ds, sec in secs:
        s = g[(g.dataset == ds) & (g.section == sec)].set_index("target")
        if 0 in s.index and 300 in s.index:
            verdict[f"{ds}|{sec}"] = dict(full=float(s.loc[0, "gain"]), t300=float(s.loc[300, "gain"]), larger=bool(s.loc[300, "gain"] > s.loc[0, "gain"]))
    n_larger = sum(v["larger"] for v in verdict.values()); mean300 = float(np.mean([v["t300"] for v in verdict.values()])) if verdict else float("nan")
    supported = (len(verdict) - n_larger) < 2 and mean300 >= 0.05
    summ = dict(per_section_target=g.to_dict("records"), verdict=verdict, n_sections=len(verdict), n_larger_at_300=n_larger, mean_gain_300=mean300,
                mean_gain_full=float(np.mean([v["full"] for v in verdict.values()])) if verdict else None,
                mean_gain_1000=float(g[g.target == 1000].gain.mean()), mean_gain_3000=float(g[g.target == 3000].gain.mean()),
                supported_by_plan_rule=bool(supported))
    json.dump(summ, open(R("v9_b2", "summary.json"), "w"), indent=1)
    lab = {0: "full", 3000: "3000", 1000: "1000", 300: "300"}
    with open(R("supp", "v9_b2_depth.tex"), "w") as fh:
        fh.write("\\begin{tabular}{llrrrrr}\\toprule\nSection & Counts per spot & \\shortstack{Median after\\\\thinning} & Linear diffusion & PCA & \\shortstack{Gain\\\\(LD $-$ PCA)} & SD over thinnings \\\\\\midrule\n")
        for ds, sec in secs:
            s = g[(g.dataset == ds) & (g.section == sec)].sort_values("target", key=lambda t: t.replace(0, 10 ** 9), ascending=False)
            for i, (_, r) in enumerate(s.iterrows()):
                nm = f"{DSN[ds]} {sec.replace('_', ' ')}" if i == 0 else ""
                fh.write(f"{nm} & {lab[r.target]} & {r.med:.0f} & {f3(r.lin)} & {f3(r.pca)} & {s3(r.gain)} & {'--' if r.n < 2 else f3(r.gain_sd)} \\\\\n")
            fh.write("\\addlinespace\n")
        fh.write("\\bottomrule\\end{tabular}\n")
    fig_b2(g, secs)
    M.update(vwTwoGainFull=s3(summ["mean_gain_full"]), vwTwoGainThreeK=s3(summ["mean_gain_3000"]), vwTwoGainOneK=s3(summ["mean_gain_1000"]),
             vwTwoGainThreeH=s3(mean300), vwTwoNLarger=str(n_larger), vwTwoNSec=str(len(verdict)),
             vwTwoVerdict="supported" if supported else "not supported")
    return summ


def fig_b2(g, secs):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    import figstyle_v9 as S; S.setup()
    # real datasets: matched-clustering mean ARI of linear diffusion and PCA (Supplementary Table "ari", matched columns) at their median counts
    ari = open(R("supp", "ari.tex")).read()
    def row(nm):
        c = [x.strip() for x in [l for l in ari.splitlines() if l.startswith(nm + " &")][0].replace("\\\\", "").split("&")]
        return [float(x) for x in c[1:11]]
    L, P = row("Linear diffusion"), row("PCA")
    # median over sections of the per-section median counts (Supplementary Table "qc")
    med = {}
    for l in open(R("supp", "qc.tex")):
        c = [x.strip() for x in l.replace("\\\\", "").split("&")]
        if len(c) > 3 and c[0] != "Section":
            ds = next((k for k in ("DLPFC", "STARmap", "MERFISH", "Breast", "Stereo") if c[0].startswith(k)), None)
            if ds:
                med.setdefault({"Breast": "Breast cancer", "Stereo": "Stereo-seq"}.get(ds, ds), []).append(float(c[3]))
    med = {k: float(np.median(v)) for k, v in med.items()}
    json.dump(med, open(R("v9_b2", "real_median_counts.json"), "w"), indent=1)
    real = {"DLPFC": (L[1] - P[1], med["DLPFC"]), "STARmap": (L[3] - P[3], med["STARmap"]), "MERFISH": (L[5] - P[5], med["MERFISH"]),
            "Breast cancer": (L[7] - P[7], med["Breast cancer"]), "Stereo-seq": (L[9] - P[9], med["Stereo-seq"])}
    W_, H_ = S.COL_MM, 80.0
    fig = S.figure(H_, W_); ax = fig.add_axes([15 / W_, 32 / H_, (W_ - 18) / W_, (H_ - 35) / H_])
    cols = ["#332288", "#117733", "#AA4499", "#DDCC77"]          # sections (not method families)
    hs = []
    for (ds, sec), col in zip(secs, cols):
        s = g[(g.dataset == ds) & (g.section == sec)].sort_values("med")
        h = ax.errorbar(s.med, s.gain, yerr=s.gain_sd.fillna(0), fmt="-o", color=col, ms=3, lw=1.0, elinewidth=0.6, capsize=1.5)
        hs.append((h, f"{DSN[ds]} {sec.replace('_', ' ').replace('block a 1', 'block A1')}, thinned"))
    off = {"STARmap": (4, 2, "left"), "MERFISH": (-5, -3, "right"), "DLPFC": (4, 2, "left"), "Breast cancer": (6, 13, "right"), "Stereo-seq": (-4, -10, "right")}
    for nm, (gn, m_) in real.items():
        ax.plot(m_, gn, marker="D", ms=4.5, mfc="white", mec=S.INK, mew=0.8, ls="none", zorder=4)
        dx, dy, ha = off[nm]
        ax.annotate(nm, (m_, gn), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=S.PT_LABEL, color=S.INK)
    ax.axhline(0, color=S.INK2, lw=0.4, zorder=0); ax.set_xscale("log")
    ax.set_xticks([100, 300, 1000, 3000, 10000]); ax.set_xticklabels(["100", "300", "1000", "3000", "10,000"]); ax.minorticks_off()
    ax.set_xlim(85, 30000); ax.set_xlabel("Median counts per spot or cell"); ax.set_ylabel("ARI, linear diffusion − PCA")
    from matplotlib.lines import Line2D
    hs.append((Line2D([], [], marker="D", ms=4.5, mfc="white", mec=S.INK, mew=0.8, ls="none"), "Real dataset, full depth"))
    fig.legend([h for h, _ in hs], [t for _, t in hs], loc="upper left", bbox_to_anchor=(2 / W_, 19 / H_), ncol=1, fontsize=S.PT_LABEL,
               handlelength=1.6, borderaxespad=0, labelspacing=0.3)
    S.save(fig, os.path.join(ROOT, "docs", "figures", "nar_figS_depth_v9"), max_width_mm=S.COL_MM)


if __name__ == "__main__":
    out = {}
    for name, fn, need in (("B1", b1, R("v9_b1", "python_clusterers.jsonl")), ("B4a", b4a, R("v9_b4a", "starts.jsonl")), ("B2", b2, R("v9_b2", "depth.jsonl"))):
        if os.path.exists(need):
            fn(); print(name, "done")
        else:
            print(name, "no data yet")
    json.dump(M, open(R("v9_numbers_extra.json"), "w"), indent=1)
    print(json.dumps(M, indent=1, ensure_ascii=False))
