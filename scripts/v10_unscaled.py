"""Manuscript V10 Run (docs/plans/plan_v10_unscaled_recluster.md): re-clustering of the unchanged (unscaled) seed-0 embeddings, and the
V9 z-scored arm completed with SEDR.

Inputs
  results/v9_b1/{python_clusterers,kmeans50,mclust}.jsonl     V9 arm (z-scored, 20 PCs) and the benchmark mixture, 13 methods
  results/v10_recluster/python_clusterers.jsonl                unscaled k-means 50 and Leiden (all methods), SEDR in every V9 arm
  results/v10_recluster/{mclust_raw,mclust_z_sedr,mclust_wb_raw}.jsonl   R mclust (scripts/v10_mclust.R, collected by v10_recluster.py)
  results/v9_b1/wb_{python,mclust}.jsonl                       whole-brain MERFISH, V9 arm
  results/v10_sedr_runs/*.json                                 SEDR regeneration: matched ARI against the stored benchmark value
Outputs
  results/v10_recluster/summary.json, results/supp/v10_recluster_{unscaled,z,perdataset,zeffect,wholebrain}.tex,
  docs/figures/nar_fig_recluster_v10.{pdf,png} (main Figure 3); run() returns macros without the vu prefix (added by v10_analysis.py).

The benchmark clustering (gmm_raw) is the 20-start Gaussian mixture on the unchanged embedding, so the unscaled arm differs from it only
in the clustering algorithm. Pairs (unscaled, z-scored): benchmark mixture / mixture on z-scored PCs, k-means, Leiden, R mclust.
    python scripts/v10_unscaled.py          (also called by scripts/v10_analysis.py)
"""
import glob, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from v9_analysis import group_mean, verdicts, grp, DSN, NAME, PLAIN  # noqa: E402  (V9 definitions, unchanged)

R = lambda *p: os.path.join(ROOT, "results", *p)
V9, V10 = R("v9_b1"), R("v10_recluster")
OUT = dict(summary=V10, supp=R("supp"), fig=os.path.join(ROOT, "docs", "figures"))   # a layout test may point these elsewhere
NAME = dict(NAME, sedr="SEDR"); PLAIN = dict(PLAIN, sedr="SEDR")
UNS = ["gmm_raw", "kmeans50_raw", "leiden_raw", "mclust_raw"]          # unscaled arm; gmm_raw is the benchmark clustering
ZS = ["gmm_z", "kmeans50", "leiden", "mclust"]                         # V9 arm: z-scored, first 20 principal components
PAIR = dict(zip(UNS, ZS)); CLS = UNS + ZS
ALG = {"gmm_raw": "Gaussian mixture", "kmeans50_raw": "$k$-means", "leiden_raw": "Leiden at $K$", "mclust_raw": "R mclust",
       "gmm_z": "Gaussian mixture", "kmeans50": "$k$-means", "leiden": "Leiden at $K$", "mclust": "R mclust"}
SHORT = {"gmm_raw": "Benchmark", "kmeans50_raw": "k-means", "leiden_raw": "Leiden", "mclust_raw": "R mclust",
         "gmm_z": "GMM", "kmeans50": "k-means", "leiden": "Leiden", "mclust": "R mclust"}
KEY = {"gmm_raw": "Bench", "kmeans50_raw": "KmU", "leiden_raw": "LeidenU", "mclust_raw": "MclustU",
       "gmm_z": "GmmZ", "kmeans50": "KmZ", "leiden": "LeidenZ", "mclust": "MclustZ"}
VSYM = {1: "+", -1: "$-$", 0: "u"}
f2 = lambda x: f"{x:.2f}".replace("-", "$-$"); f3 = lambda x: f"{x:.3f}"; s3 = lambda x: f"{x:+.3f}".replace("-", "$-$")


def jl(p):
    return [json.loads(l) for l in open(p)] if os.path.exists(p) else []


def ok(rows):
    return [x for x in rows if x.get("status", "ok") == "ok" and x.get("ARI") is not None]


def load():
    v9 = ok(jl(os.path.join(V9, "python_clusterers.jsonl")) + jl(os.path.join(V9, "kmeans50.jsonl")) + jl(os.path.join(V9, "mclust.jsonl")))
    v9 = [x for x in v9 if x["clusterer"] in ("gmm_raw", "gmm_z", "kmeans50", "leiden", "mclust")]      # V9's 20-start k-means is not used
    v10_all = jl(os.path.join(V10, "python_clusterers.jsonl"))
    for f in ("mclust_raw.jsonl", "mclust_z_sedr.jsonl", "mclust_wb_raw.jsonl"):
        v10_all += jl(os.path.join(V10, f))
    v10 = ok(v10_all)
    sec = pd.DataFrame(v9 + [x for x in v10 if not x.get("wholebrain")])
    sec["section"] = sec["section"].astype(str); sec["group"] = [grp(d, s) for d, s in zip(sec.dataset, sec.section)]
    assert not sec.duplicated(["dataset", "section", "method", "clusterer"]).any(), "duplicate records"
    wb = pd.DataFrame(ok(jl(os.path.join(V9, "wb_python.jsonl")) + jl(os.path.join(V9, "wb_mclust.jsonl"))) + [x for x in v10 if x.get("wholebrain")])
    wb = wb[wb.clusterer.isin(CLS)]
    failed = [dict(dataset=x["dataset"], section=x["section"], method=x["method"], clusterer=x["clusterer"], status=x.get("status"),
                   error=str(x.get("error", ""))[:200]) for x in v10_all if x.get("status", "ok") != "ok"]
    return sec, wb, failed


def means_of(complete, cls, meths):
    return {c: {m: group_mean(complete[c].xs(m, level="method").reset_index().rename(columns={c: "ARI"}))[0] for m in meths} for c in cls}


def rho(a, b, meths):
    return float(spearmanr([a[m] for m in meths], [b[m] for m in meths])[0])


def sedr_reproduction():
    rows = [json.load(open(f)) for f in sorted(glob.glob(R("v10_sedr_runs", "*__sedr__s0.json")))]
    rows = [r for r in rows if r.get("status") == "ok"]
    d = np.array([r["abs_diff"] for r in rows]) if rows else np.array([np.nan])
    return dict(n=len(rows), n_exact=int((d < 1e-6).sum()), n_within_001=int((d <= 0.01).sum()), max_abs=float(np.nanmax(d)),
                mean_abs=float(np.nanmean(d)), differ=[f"{r['dataset']}/{r['section']}" for r in rows if r["abs_diff"] > 0.01],
                mean_regen=float(np.mean([r["matched_ARI"] for r in rows])) if rows else None,
                mean_stored=float(np.mean([r["stored_matched_ARI"] for r in rows])) if rows else None)


def wholebrain(wb):
    if wb.empty:
        return None
    cls = [c for c in CLS if c in set(wb.clusterer)]
    piv = wb.pivot_table(index=["section", "method"], columns="clusterer", values="ARI").dropna(subset=cls)
    nsec = piv.groupby(level="method").size(); keep = nsec[nsec == nsec.max()].index
    mean = piv.groupby(level="method").mean().loc[keep]
    rk = mean.rank(ascending=False, method="min").astype(int)
    return dict(clusterers=cls, n_sections=int(nsec.max()), methods=list(mean.index), means=mean.to_dict(), ranks=rk.to_dict(),
                rho={c: float(spearmanr(mean["gmm_raw"], mean[c])[0]) for c in cls if c != "gmm_raw"},
                ld_rank={c: int(rk.loc["linear_diffusion", c]) for c in cls} if "linear_diffusion" in rk.index else {})


def run(figure=True):
    sec, wb, failed = load()
    cls = [c for c in CLS if c in set(sec.clusterer)]
    piv = sec.pivot_table(index=["dataset", "section", "group", "method"], columns="clusterer", values="ARI")
    complete = piv.dropna(subset=cls)
    meths = sorted(set(complete.index.get_level_values("method")))
    nsec = complete.groupby(level="method").size()
    means = means_of(complete, cls, meths)
    ranks = {c: pd.Series(means[c]).rank(ascending=False, method="min").astype(int).to_dict() for c in cls}
    rho_b = {c: rho(means["gmm_raw"], means[c], meths) for c in cls if c != "gmm_raw"}
    within = {arm: [rho(means[a], means[b], meths) for i, a in enumerate(cl) for b in cl[i + 1:]]
              for arm, cl in (("unscaled", [c for c in UNS if c in cls]), ("z", [c for c in ZS if c in cls]))}
    uz = {u: rho(means[u], means[PAIR[u]], meths) for u in UNS if u in cls and PAIR[u] in cls}
    zeff = {m: {u: means[PAIR[u]][m] - means[u][m] for u in uz} for m in meths}                  # z-scored minus unscaled, per clusterer
    zeff_mean = {m: float(np.mean(list(v.values()))) for m, v in zeff.items()}
    ld = {c: ranks[c]["linear_diffusion"] for c in cls}
    per_ds, ld_ds = {}, {}
    for ds in DSN:
        if ds not in set(complete.index.get_level_values("dataset")):
            continue
        sub = complete.xs(ds, level="dataset"); mm = {c: sub[c].groupby(level="method").mean() for c in cls}
        mi = [m for m in meths if m in mm["gmm_raw"].index]
        per_ds[ds] = {c: float(spearmanr(mm["gmm_raw"][mi], mm[c][mi])[0]) for c in cls if c != "gmm_raw"}
        ld_ds[ds] = {c: int(mm[c][mi].rank(ascending=False, method="min")["linear_diffusion"]) for c in cls}
    diff = verdicts(complete, cls, meths)
    comp = [m for m in meths if m != "linear_diffusion"]
    above = {c: sum(diff[(c, m)][3] == 1 for m in comp) for c in cls}; below = {c: sum(diff[(c, m)][3] == -1 for m in comp) for c in cls}
    lmis = sec[(sec.clusterer == "leiden_raw") & (sec.k_found != sec.K)]
    lmis_z = sec[(sec.clusterer == "leiden") & (sec.k_found != sec.K)]
    W = wholebrain(wb); rep = sedr_reproduction()
    # reading fixed in advance (plan, "Reading"): all unscaled correlations >= 0.8 and linear diffusion's rank within 2 of the benchmark
    un = [c for c in UNS if c in cls and c != "gmm_raw"]
    agree = bool(un) and all(rho_b[c] >= 0.8 for c in un) and max(abs(ld[c] - ld["gmm_raw"]) for c in un) <= 2
    out = dict(complete_arms=cls, n_complete=int(len(complete)), n_per_method=nsec.to_dict(), methods=meths, means=means, ranks=ranks,
               rho_benchmark=rho_b, rho_within=within, rho_unscaled_vs_z=uz, z_effect=zeff, z_effect_mean=zeff_mean, ld_rank=ld,
               per_dataset_rho=per_ds, ld_rank_per_dataset=ld_ds, diff={f"{c}|{m}": v for (c, m), v in diff.items()},
               n_above_zero=above, n_below_zero=below, leiden_k_mismatch=lmis[["dataset", "section", "method", "K", "k_found"]].to_dict("records"),
               leiden_k_mismatch_z=lmis_z[["dataset", "section", "method", "K", "k_found"]].to_dict("records"),
               failed=failed, sedr_reproduction=rep, wholebrain=W,
               reading="unscaled orders agree: feature processing" if agree else "unscaled orders still differ: clustering algorithm",
               finished=all(c in cls for c in CLS) and len(meths) == 14)
    os.makedirs(OUT["summary"], exist_ok=True); json.dump(out, open(os.path.join(OUT["summary"], "summary.json"), "w"), indent=1)
    order = sorted(meths, key=lambda m: -means["gmm_raw"][m])
    tables(out, cls, order, comp, diff, W)
    if figure:
        fig(out, cls, order, comp, diff, W)
    return macros(out, cls, order, rep, W, agree)


def tables(o, cls, order, comp, diff, W):
    means, ranks = o["means"], o["ranks"]; n1 = len(comp)
    for arm, cl in (("unscaled", [c for c in UNS if c in cls]), ("z", [c for c in ZS if c in cls])):
        with open(os.path.join(OUT["supp"], f"v10_recluster_{arm}.tex"), "w") as fh:
            fh.write("\\begin{tabular}{l" + "rrc" * len(cl) + "}\\toprule\n& " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{ALG[c]}}}" for c in cl)
                     + " \\\\\nMethod & " + " & ".join("ARI & rank & LD" for _ in cl) + " \\\\\\midrule\n")
            for m in order:
                fh.write(f"{NAME[m]} & " + " & ".join(f"{f3(means[c][m])} & {ranks[c][m]} & {'--' if m == 'linear_diffusion' else VSYM[diff[(c, m)][3]]}"
                                                     for c in cl) + " \\\\\n")
            fh.write("\\midrule\\emph{Spearman with benchmark order} & " + " & ".join(
                "\\multicolumn{3}{c}{--}" if c == "gmm_raw" else f"\\multicolumn{{3}}{{c}}{{{f2(o['rho_benchmark'][c])}}}" for c in cl) + " \\\\\n")
            if arm == "z":
                fh.write("\\emph{Spearman with the unscaled order} & " + " & ".join(
                    (f"\\multicolumn{{3}}{{c}}{{{f2(o['rho_unscaled_vs_z'][u])}}}" if u in o['rho_unscaled_vs_z'] else "\\multicolumn{3}{c}{--}") for u in UNS if PAIR[u] in cl) + " \\\\\n")
            fh.write("\\emph{Interval above zero (+)} & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{o['n_above_zero'][c]} of {n1}}}" for c in cl) + " \\\\\n")
            fh.write("\\emph{Interval below zero ($-$)} & " + " & ".join(f"\\multicolumn{{3}}{{c}}{{{o['n_below_zero'][c]} of {n1}}}" for c in cl)
                     + " \\\\\n\\bottomrule\\end{tabular}\n")
    oc = [c for c in cls if c != "gmm_raw"]
    hdr = lambda c: ("U: " if c in UNS else "Z: ") + SHORT[c]
    with open(os.path.join(OUT["supp"], "v10_recluster_perdataset.tex"), "w") as fh:
        fh.write("\\begin{tabular}{l" + "r" * len(oc) + "|" + "r" * len(cls) + "}\\toprule\n& \\multicolumn{" + str(len(oc)) + "}{c|}{Spearman with benchmark order} & \\multicolumn{"
                 + str(len(cls)) + "}{c}{Rank of linear diffusion} \\\\\nDataset & " + " & ".join(hdr(c) for c in oc) + " & " + " & ".join(hdr(c) for c in cls) + " \\\\\\midrule\n")
        for ds in o["per_dataset_rho"]:
            fh.write(f"{DSN[ds]} & " + " & ".join(f2(o['per_dataset_rho'][ds][c]) for c in oc) + " & " + " & ".join(str(o['ld_rank_per_dataset'][ds][c]) for c in cls) + " \\\\\n")
        fh.write("\\midrule\\emph{Seven groups} & " + " & ".join(f2(o['rho_benchmark'][c]) for c in oc) + " & " + " & ".join(str(o['ld_rank'][c]) for c in cls) + " \\\\\n")
        if W:
            fh.write("Whole-brain MERFISH & " + " & ".join(f2(W["rho"][c]) if c in W["rho"] else "--" for c in oc) + " & "
                     + " & ".join(str(W["ld_rank"][c]) if c in W.get("ld_rank", {}) else "--" for c in cls) + " \\\\\n")
        fh.write("\\bottomrule\\end{tabular}\n")
    uz = [u for u in UNS if u in o["rho_unscaled_vs_z"]]
    with open(os.path.join(OUT["supp"], "v10_recluster_zeffect.tex"), "w") as fh:
        fh.write("\\begin{tabular}{l" + "r" * (len(uz) + 1) + "}\\toprule\nMethod & " + " & ".join(ALG[u] for u in uz) + " & Mean \\\\\\midrule\n")
        for m in sorted(order, key=lambda m: o["z_effect_mean"][m]):
            fh.write(f"{NAME[m]} & " + " & ".join(s3(o['z_effect'][m][u]) for u in uz) + f" & {s3(o['z_effect_mean'][m])} \\\\\n")
        fh.write("\\midrule\\emph{Spearman, unscaled with z-scored order} & " + " & ".join(f2(o['rho_unscaled_vs_z'][u]) for u in uz) + " & \\\\\n\\bottomrule\\end{tabular}\n")
    if W:
        wc = W["clusterers"]
        with open(os.path.join(OUT["supp"], "v10_recluster_wholebrain.tex"), "w") as fh:
            fh.write("\\begin{tabular}{l" + "rr" * len(wc) + "}\\toprule\n& " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{hdr(c)}}}" for c in wc)
                     + " \\\\\nMethod & " + " & ".join("ARI & rank" for _ in wc) + " \\\\\\midrule\n")
            for m in sorted(W["methods"], key=lambda m: -W["means"]["gmm_raw"][m]):
                fh.write(f"{NAME[m]} & " + " & ".join(f"{f3(W['means'][c][m])} & {W['ranks'][c][m]}" for c in wc) + " \\\\\n")
            fh.write("\\midrule\\emph{Spearman with benchmark order} & " + " & ".join(
                "\\multicolumn{2}{c}{--}" if c == "gmm_raw" else f"\\multicolumn{{2}}{{c}}{{{f2(W['rho'][c])}}}" for c in wc) + " \\\\\n\\bottomrule\\end{tabular}\n")


def macros(o, cls, order, rep, W, agree):
    M = {}
    oc_u = [c for c in UNS if c in cls and c != "gmm_raw"]; oc_z = [c for c in ZS if c in cls]
    M["RcNMeth"] = str(len(o["methods"])); M["RcNComp"] = str(len(o["methods"]) - 1); M["RcN"] = str(o["n_complete"])
    for c in cls:
        k = KEY[c]
        M[f"RcRankLin{k}"] = str(o["ld_rank"][c]); M[f"RcAbove{k}"] = str(o["n_above_zero"][c]); M[f"RcBelow{k}"] = str(o["n_below_zero"][c])
        M[f"RcTop{k}"] = PLAIN[max(o["means"][c], key=o["means"][c].get)].replace("λ = ", "$\\lambda=$")
        if c != "gmm_raw":
            M[f"RcRho{k}"] = f2(o["rho_benchmark"][c])
    if oc_u:
        M["RcRhoUMin"], M["RcRhoUMax"] = f2(min(o["rho_benchmark"][c] for c in oc_u)), f2(max(o["rho_benchmark"][c] for c in oc_u))
        M["RcLdRankUMax"] = str(max(o["ld_rank"][c] for c in ["gmm_raw"] + oc_u))
    if oc_z:
        M["RcRhoZMin"], M["RcRhoZMax"] = f2(min(o["rho_benchmark"][c] for c in oc_z)), f2(max(o["rho_benchmark"][c] for c in oc_z))
        M["RcLdRankZMax"] = str(max(o["ld_rank"][c] for c in oc_z))
    for arm, k in (("unscaled", "U"), ("z", "Z")):
        if o["rho_within"][arm]:
            M[f"RcWithin{k}Min"], M[f"RcWithin{k}Max"] = f2(min(o["rho_within"][arm])), f2(max(o["rho_within"][arm]))
    if o["rho_unscaled_vs_z"]:
        v = o["rho_unscaled_vs_z"]; M["RcUzMin"], M["RcUzMax"] = f2(min(v.values())), f2(max(v.values()))
    ze = o["z_effect_mean"]
    for m, k in (("pca_gmm", "Pca"), ("nichepca", "Nichepca"), ("linear_diffusion", "Lin"), ("sedr", "Sedr")):
        if m in ze:
            M[f"RcZEff{k}"] = s3(ze[m])
    lo = sorted(ze, key=ze.get)
    M["RcZEffMostName"] = PLAIN[lo[0]]; M["RcZEffMost"] = s3(ze[lo[0]])
    dl = o["ld_rank_per_dataset"].get("dlpfc", {})
    if dl:
        u = [dl[c] for c in oc_u]; z = [dl[c] for c in oc_z]
        if u:
            M["RcLdDlpfcULo"], M["RcLdDlpfcUHi"] = str(min(u)), str(max(u))
        if z:
            M["RcLdDlpfcZLo"], M["RcLdDlpfcZHi"] = str(min(z)), str(max(z))
    M["RcLeidenMis"] = str(len(o["leiden_k_mismatch"])); M["RcFailed"] = str(len(o["failed"]))
    M["RcLeidenMisZ"] = str(len(o["leiden_k_mismatch_z"]))
    nm0 = lambda m: PLAIN[m].replace("λ = ", "$\\lambda=$").replace("Linear diffusion", "linear diffusion")
    M["RcLeidenMisMeth"] = ", ".join(nm0(m) for m in sorted({r["method"] for r in o["leiden_k_mismatch"]}, key=lambda m: PLAIN[m].lower())) or "none"
    M["RcLeidenMisZMeth"] = ", ".join(nm0(m) for m in sorted({r["method"] for r in o["leiden_k_mismatch_z"]}, key=lambda m: PLAIN[m].lower())) or "none"
    for key, k in (("leiden_k_mismatch", "U"), ("leiden_k_mismatch_z", "Z")):
        L = o[key]; M[f"RcLeidenMisAniso{k}"] = str(sum(r["method"] == "anisost" for r in L))
        M[f"RcLeidenMisAnisoMax{k}"] = str(max([r["k_found"] - r["K"] for r in L if r["method"] == "anisost"] or [0]))
        M[f"RcLeidenMisOneOff{k}"] = str(sum(abs(r["k_found"] - r["K"]) == 1 for r in L if r["method"] != "anisost"))
        M[f"RcLeidenMisOther{k}"] = str(sum(r["method"] != "anisost" for r in L))
    M["RcLeidenMisNMeth"] = str(len({r["method"] for r in o["leiden_k_mismatch"]})); M["RcLeidenMisZNMeth"] = str(len({r["method"] for r in o["leiden_k_mismatch_z"]}))
    M["RcSedrN"] = str(rep["n"]); M["RcSedrExact"] = str(rep["n_exact"]); M["RcSedrWithin"] = str(rep["n_within_001"])
    M["RcSedrMaxDiff"] = f3(rep["max_abs"]); M["RcSedrNDiffer"] = str(len(rep["differ"]))
    if W:
        M["RcWbN"] = str(len(W["methods"]))
        for c in W["clusterers"]:
            if c in W["ld_rank"]:
                M[f"RcWbRankLin{KEY[c]}"] = str(W["ld_rank"][c])
            if c in W["rho"]:
                M[f"RcWbRho{KEY[c]}"] = f2(W["rho"][c])
    M["RcReadingAgree"] = "1" if agree else "0"
    # V10 text: lists of verdicts, ranges over all other clusterers (both arms), ordinals
    ORD = "zeroth first second third fourth fifth sixth seventh eighth ninth tenth eleventh twelfth thirteenth fourteenth fifteenth".split()
    lst = lambda ms: (", ".join(ms[:-1]) + " and " + ms[-1]) if len(ms) > 1 else (ms[0] if ms else "none")
    nm = lambda m: PLAIN[m].replace("λ = ", "$\\lambda=$").replace("Linear diffusion", "linear diffusion")
    comp = [m for m in order if m != "linear_diffusion"]
    for c in cls:
        M[f"RcAboveList{KEY[c]}"] = lst([nm(m) for m in comp if o["diff"][f"{c}|{m}"][3] == 1])
        M[f"RcBelowList{KEY[c]}"] = lst([nm(m) for m in comp if o["diff"][f"{c}|{m}"][3] == -1])
    oc = oc_u + oc_z
    pd_ = o["per_dataset_rho"]; vals = []
    for ds, k in (("dlpfc", "Dlpfc"), ("starmap", "Starmap"), ("merfish", "Merfish"), ("brca", "Brca"), ("stereo", "Stereo")):
        if ds in pd_:
            v = [pd_[ds][c] for c in oc]; vals += v
            M[f"RcRhoDs{k}Lo"], M[f"RcRhoDs{k}Hi"] = f2(min(v)), f2(max(v))
    M["RcNRhoDs"] = str(len(vals)); M["RcNRhoDsBelowHalf"] = str(sum(v < 0.5 for v in vals))
    if dl:
        a = [dl[c] for c in oc]
        M["RcLdDlpfcAllLo"], M["RcLdDlpfcAllHi"] = str(min(a)), str(max(a))
        M["RcLdDlpfcAllLoOrd"], M["RcLdDlpfcAllHiOrd"] = ORD[min(a)], ORD[max(a)]
        M["RcLdDlpfcBench"] = str(dl["gmm_raw"])
    a = [o["ld_rank"][c] for c in oc]
    M["RcLdRankAllMax"] = str(max(a)); M["RcLdRankAllMaxOrd"] = ORD[max(a)]
    M["RcLdRankUMaxOrd"] = ORD[max(o["ld_rank"][c] for c in oc_u)] if oc_u else "--"
    sec_name = lambda t: "breast cancer" if t.startswith("brca/") else (DSN[t.split("/")[0]] + " " + t.split("/")[1]).replace("_", "\\_")
    M["RcSedrDifferList"] = lst([sec_name(t) for t in rep["differ"]])
    if W:
        wo = [c for c in W["clusterers"] if c != "gmm_raw"]
        M["RcWbLdRankLo"] = str(min(W["ld_rank"][c] for c in wo)); M["RcWbLdRankHi"] = str(max(W["ld_rank"][c] for c in wo))
        M["RcWbRhoLo"] = f2(min(W["rho"][c] for c in wo)); M["RcWbRhoHi"] = f2(max(W["rho"][c] for c in wo))
        M["RcWbNClust"] = str(len(wo))
    return M


def fig(o, cls, order, comp, diff, W):
    """Main Figure 3 (V10): A, rank of each method under each clusterer, unscaled and z-scored arms; B, linear diffusion minus each
    method under each clusterer (estimate, coloured by the 95% interval); C, Spearman correlation with the benchmark order per dataset."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    import figstyle_v10 as S; S.setup()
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
    H = YCT + RH * nC + 1.0 + 2.0
    Wmm = S.WIDTH_MM - 2.0; fig_ = S.figure(H, width_mm=Wmm)        # the drawing axes spans the canvas; save adds 1 mm each side
    ax = fig_.add_axes([0, 0, 1, 1]); ax.set_xlim(0, Wmm); ax.set_ylim(H, 0); ax.axis("off")
    txt = lambda x, y, s, **k: ax.text(x, y, s, fontsize=k.pop("fs", S.PT_LABEL), **k)
    # arm headers and clusterer names (rotated), shared by A and B
    for x_of, w in ((xa, CWA), (xb, CWB)):
        for arm, cl, nm in (("u", [c for c in cls if c in UNS], "Unscaled"), ("z", [c for c in cls if c in ZS], "z-scored")):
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
    S.letter(fig_, 1, YH - 5, "A"); txt(6, YH - 4.6, "Rank by mean ARI (1 = best)", fontweight="bold", fs=S.PT_TITLE, va="top")
    # B: linear diffusion minus method
    for i, m in enumerate(order):
        for j, c in enumerate(cls):
            x, y = xb(j), YT + RH * i
            if m == "linear_diffusion":
                ax.add_patch(Rectangle((x, y), CWB, RH, fc="white", ec="white", lw=0.6))
                continue
            est, lo, hi, v = diff[(c, m)]
            fc = S.UP if v == 1 else (S.DOWN if v == -1 else S.NONE)
            ax.add_patch(Rectangle((x, y), CWB, RH, fc=fc, ec="white", lw=0.6))
            txt(x + CWB / 2, y + RH / 2, f"{est:+.2f}".replace("-", "−"), ha="center", va="center", color=S.text_on(fc))
    txt((xb(0) + xb(len(cls) - 1) + CWB) / 2, YT + RH * (iL + 0.5), "reference", ha="center", va="center", color=S.INK2)
    for j, c in enumerate(cls):
        txt(xb(j) + CWB / 2, ys + RH / 2, f"{o['n_above_zero'][c]}", ha="center", va="center")
    txt(xb(len(cls) - 1) + CWB + 1.0, ys + RH / 2, f"of {len(comp)}", ha="left", va="center")
    txt(xb(0) - 1.0, ys + RH / 2, "Above 0:", ha="right", va="center")
    S.letter(fig_, XB0 - 5, YH - 5, "B"); txt(XB0, YH - 4.6, "Linear diffusion − method (ARI)", fontweight="bold", fs=S.PT_TITLE, va="top")
    # C: per-dataset Spearman with the benchmark order
    oc = [c for c in cls if c != "gmm_raw"]
    rows = [(DSN[d], o["per_dataset_rho"][d]) for d in o["per_dataset_rho"]] + [("Seven groups", o["rho_benchmark"])]
    if W:
        rows.append(("Whole-brain MERFISH", W["rho"]))
    S.letter(fig_, 1, YC - 4, "C"); txt(6, YC - 3.6, "Spearman correlation with the benchmark order, per dataset", fontweight="bold", fs=S.PT_TITLE, va="top")
    CWC = CWB; XC0 = 40.0
    xc = lambda j: XC0 + CWC * j + (GAP if oc[j] in ZS else 0)
    for j, c in enumerate(oc):
        txt(xc(j) + CWC / 2, YCT - 1.0, SHORT[c], rotation=90, ha="center", va="bottom")
    for arm, cl, nm in (("u", [c for c in oc if c in UNS], "Unscaled"), ("z", [c for c in oc if c in ZS], "z-scored")):
        if cl:
            x0, x1 = xc(oc.index(cl[0])), xc(oc.index(cl[-1])) + CWC
            ax.plot([x0 + 0.3, x1 - 0.3], [YCT - 14.5, YCT - 14.5], color=S.INK2, lw=0.6)
            txt((x0 + x1) / 2, YCT - 15.1, nm, ha="center", va="bottom")
    for i, (nm, r) in enumerate(rows):
        y = YCT + RH * i + (1.0 if nm in ("Seven groups", "Whole-brain MERFISH") else 0)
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
    for k_, (fc, lab) in enumerate(((S.UP, "interval above zero"), (S.DOWN, "interval below zero"), (S.NONE, "unresolved"))):
        yy = YCT + 0.0 + 4.2 * k_
        ax.add_patch(Rectangle((xcb, yy), 2.5, 2.5, fc=fc, ec=S.GRID if fc == S.NONE else fc, lw=0.5))
        txt(xcb + 3.5, yy + 1.25, lab, va="center")
    S.family_key(fig_, xcb, YCT + 14.5, ncol=1)
    S.save(fig_, os.path.join(OUT["fig"], "nar_fig_recluster_v10"))


if __name__ == "__main__":
    M = run()
    S_ = json.load(open(os.path.join(V10, "summary.json")))
    print("arms:", S_["complete_arms"], "methods:", len(S_["methods"]), "complete rows:", S_["n_complete"], "finished:", S_["finished"])
    print("reading:", S_["reading"])
    for k, v in sorted(M.items()):
        print(f"vu{k} = {v}")
