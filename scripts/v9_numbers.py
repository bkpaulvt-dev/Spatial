"""Manuscript V9 numbers -> results/paper_macros_v9.tex (prefix vw; \\renewcommand for macros of earlier versions that V9 changes).
  python scripts/v9_numbers.py"""
import json, math, os, re
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = lambda *p: os.path.join(ROOT, "results", *p)
M, RE = {}, {}

# BayesSpace (Visium only) counted as unresolved in every analysis (co-author review of V8): brain-only counts
cb = json.load(open(R("stats_cluster_aware_brain.json"))); vb = [v for v in cb["comparisons"].values() if v["protocol"] == "robust"]
cat = lambda v: "unresolved" if "bayes" in v["method"].lower() else v["category"]
RE["nRobBetterBrain"] = str(sum(cat(v) == "baseline_better" for v in vb)); RE["nRobUnresBrain"] = str(sum(cat(v) == "unresolved" for v in vb))

# leave-one-dataset-out counts with the same rule
drop = {}
for d, mac in (("starmap", "nDropStarmap"), ("merfish", "nDropMerfish"), ("brca", "nDropBrca"), ("stereo", "nDropStereo")):
    j = json.load(open(R(f"stats_cluster_aware_drop_{d}.json"))); rob = [v for v in j["comparisons"].values() if v["protocol"] == "robust"]
    drop[d] = sum(cat(v) == "baseline_better" for v in rob); RE[mac] = str(drop[d])
RE["nDropMin"], RE["nDropMax"] = str(min(drop.values())), str(max(drop.values()))

# added methods with matched clustering and whole-brain MERFISH with matched clustering (scripts/v9_added_matched.py; Figure 4D, E)
if os.path.exists(R("v9_added_matched.json")):
    A = json.load(open(R("v9_added_matched.json")))
    s3 = lambda x: f"{x:+.3f}".replace("-", "$-$")
    K = {"cellcharter": "CellCharter", "mender": "MENDER", "precast": "PRECAST", "drsc": "DRSC", "spatialpca": "SpatialPCA"}
    for m, k in K.items():
        v = A["methods"][m]["matched"]
        M[f"vwMat{k}D"], M[f"vwMat{k}Lo"], M[f"vwMat{k}Hi"] = s3(v["delta"]), s3(v["ci95"][0]), s3(v["ci95"][1])
    M["vwMatNResolved"] = str(sum(A["methods"][m]["matched"]["ci95"][0] > 0 for m in K))
    wb = A["wholebrain"]["methods"]
    for proto, key in (("own", "Own"), ("matched", "Mat")):
        means = {m: v[proto]["mean"] for m, v in wb.items() if proto in v and v[proto].get("n_sections") == 3}
        order = sorted(means, key=lambda m: -means[m])
        M[f"vwWb{key}RankLin"] = str(order.index("linear_diffusion") + 1); M[f"vwWb{key}N"] = str(len(order))
        M[f"vwWb{key}Above"] = ", ".join({"spaceflow": "SpaceFlow", "nichepca": "NichePCA", "mender": "MENDER", "cellcharter": "CellCharter",
                                          "stagate": "STAGATE", "bass": "BASS"}.get(m, m) for m in order[:order.index("linear_diffusion")])
    for m, k in (("spaceflow", "Spaceflow"), ("nichepca", "Nichepca"), ("stagate", "Stagate"), ("cellcharter", "Cellcharter"), ("mender", "Mender"), ("linear_diffusion", "Lin")):
        hu = lambda x: f"{math.floor(x * 1000 + 0.5 + 1e-9) / 1000:.3f}"   # half up from the stored four decimals, as the \\rvAllen* macros
        M[f"vwWbOwn{k}"] = hu(wb[m]['own']['mean']); M[f"vwWbMat{k}"] = hu(wb[m]['matched']['mean'])

# Figure 2D, E (scripts/make_fig_robust_v9.py)
if os.path.exists(R("v9_fig2_numbers.json")):
    F = json.load(open(R("v9_fig2_numbers.json")))
    NM = {"deepst": "DeepST", "spatial_mgcn": "Spatial-MGCN", "ccst": "CCST", "spaceflow": "SpaceFlow", "banksy_l0.8": "BANKSY $\\lambda=0.8$"}
    M["vwFigTwoN"], M["vwFigTwoNAbove"] = str(F["D_n"]), str(F["D_n_range_above_0p03"])
    M["vwFigTwoMedRange"] = f"{F['D_median_range_all']:.2f}"
    M["vwFigTwoBestMean"] = f"{F['E_gain_mean_all']:+.3f}"; M["vwFigTwoBestNPos"] = str(F["E_n_methods_positive"])
    M["vwFigTwoBestNMeth"] = str(len(F["E_gain_by_method"]))
    neg = [m for m, v in sorted(F["E_gain_by_method"].items(), key=lambda t: t[1]) if v < 0]
    M["vwFigTwoBestNeg"] = ", ".join(NM.get(m, m) for m in neg[:-1]) + (" and " if len(neg) > 1 else "") + NM.get(neg[-1], neg[-1]) if neg else "none"

# Run 1 (re-clustering) details from the summaries written by scripts/v9_analysis.py
if os.path.exists(R("v9_b1", "summary.json")):
    B = json.load(open(R("v9_b1", "summary.json")))
    f2 = lambda x: f"{x:.2f}".replace("-", "$-$")
    NM = {"linear_diffusion": "linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "graphst": "GraphST", "stagate": "STAGATE",
          "spaceflow": "SpaceFlow", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST", "banksy_l0.2": "BANKSY $\\lambda=0.2$",
          "banksy_l0.8": "BANKSY $\\lambda=0.8$", "nichepca": "NichePCA"}
    lst = lambda ms: ", ".join(NM[m] for m in ms[:-1]) + (" and " if len(ms) > 1 else "") + NM[ms[-1]] if ms else "none"
    for ds, k in (("dlpfc", "Dlpfc"), ("starmap", "Starmap"), ("merfish", "Merfish"), ("brca", "Brca"), ("stereo", "Stereo")):
        v = list(B["per_dataset_rho"][ds].values()); M[f"vwBoneRho{k}Lo"], M[f"vwBoneRho{k}Hi"] = f2(min(v)), f2(max(v))
        M[f"vwBoneLdRank{k}Lo"], M[f"vwBoneLdRank{k}Hi"] = str(min(B["ld_rank_per_dataset"][ds].values())), str(max(B["ld_rank_per_dataset"][ds].values()))
    for c, k in (("gmm_z", "Z"), ("kmeans50", "Km"), ("leiden", "Leiden"), ("mclust", "Mclust"), ("gmm_raw", "Raw")):
        ahead = sorted([m for m in B["methods"] if m != "linear_diffusion" and B["diff"][f"{c}|{m}"][3] == -1], key=lambda m: B["diff"][f"{c}|{m}"][0])
        behind = sorted([m for m in B["methods"] if m != "linear_diffusion" and B["diff"][f"{c}|{m}"][3] == 1], key=lambda m: -B["diff"][f"{c}|{m}"][0])
        M[f"vwBoneAheadList{k}"] = lst(ahead); M[f"vwBoneBehindList{k}"] = lst(behind)
    rr = [v for kk, v in B["spearman"].items() if kk.startswith("gmm_raw|")]
    M["vwBoneNmethTot"] = str(len(B["methods"]))
if os.path.exists(R("v9_b1", "summary_wholebrain.json")):
    Wb = json.load(open(R("v9_b1", "summary_wholebrain.json")))
    M["vwWbLdRankLo"], M["vwWbLdRankHi"] = str(min(Wb["ld_rank"].values())), str(max(Wb["ld_rank"].values()))
    M["vwWbRhoLo"], M["vwWbRhoHi"] = f"{min(Wb['rho'].values()):.2f}", f"{max(Wb['rho'].values()):.2f}"

if os.path.exists(R("v9_numbers_extra.json")):
    M.update(json.load(open(R("v9_numbers_extra.json"))))

with open(R("paper_macros_v9.tex"), "w") as fh:
    fh.write("% generated by scripts/v9_numbers.py (manuscript V9)\n")
    for k, v in sorted(RE.items()):
        fh.write(f"\\providecommand{{\\{k}}}{{}}\\renewcommand{{\\{k}}}{{{v}}}\n")
    for k, v in sorted(M.items()):
        v = re.sub(r"^-(?=\d)", "$-$", str(v))          # a leading minus sign as a math minus
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(open(R("paper_macros_v9.tex")).read())
