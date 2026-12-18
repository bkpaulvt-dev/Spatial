"""Manuscript V11 numbers (prefix vn): results/variation/summary.json (scripts/variation_analysis.py, N1 to N3) and
results/markers/summary.json (scripts/marker_analysis.py, N4) -> results/paper_macros_variation.tex. Macro names are letters only.
    python scripts/variation_macros.py
"""
import json, os, re

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
R = lambda *p: os.path.join(ROOT, "results", *p)
O = json.load(open(R("variation", "summary.json")))
K = json.load(open(R("markers", "summary.json"))) if os.path.exists(R("markers", "summary.json")) else None
M = {}
pc = lambda x: f"{100 * x:.0f}"
f2 = lambda x: f"{x:.2f}"
NUM = {"1": "One", "3": "Three", "5": "Five", "10": "Ten", "20": "Twenty", "50": "Fifty"}

# N1, Model A (noise; Gaussian mixture; k-means as a check)
for clu, c in (("gmm", ""), ("kmeans", "Km")):
    for sub, s in (("all", "All"), ("learned", "Learned")):
        sh = O["model_a"][clu][sub]["share"]
        for k, n in (("method", "Meth"), ("method_section", "Ms"), ("seed", "Seed"), ("start", "Start")):
            M[f"A{c}{n}{s}"] = pc(sh[k])
        M[f"A{c}Noise{s}"] = pc(sh["seed"] + sh["start"])
ps = O["model_a"]["gmm"]["all"]["per_section"]
for k, n in (("method", "Meth"), ("start", "Start"), ("seed", "Seed")):
    v = [d[k] for d in ps.values()]; M[f"ASec{n}Lo"], M[f"ASec{n}Hi"] = pc(min(v)), pc(max(v))
lme = O["model_a"].get("lme4_gmm", {})
if lme:
    dif = []
    for sub in ("all", "learned"):
        v = lme[sub]; tot = sum(v[k] for k in ("method", "method_section", "seed", "start"))
        dif += [abs(v[k] / tot - O["model_a"]["gmm"][sub]["share"][k]) for k in ("method", "method_section", "seed", "start")]
    M["ALmeMaxDiff"] = f"{100 * max(dif):.1f}"
# N1, Model B (protocol)
for sub, s in (("all", ""), ("no_leiden", "Nl"), ("learned", "Ln")):
    b = O["model_b"][sub]
    for k, n in (("method", "Meth"), ("method_section", "Ms"), ("protocol", "Prot"), ("residual", "Res"), ("clusterer", "Clus"),
                 ("scaling", "Scal"), ("method_clusterer", "MxC"), ("method_scaling", "MxS")):
        M[f"B{s}{n}"] = pc(b["share"][k])
    for k, n in (("method", "Meth"), ("protocol", "Prot")):
        M[f"B{s}{n}Lo"], M[f"B{s}{n}Hi"] = pc(b["ci"][k][0]), pc(b["ci"][k][1])
    if "max_shift_points" in b:
        M[f"B{s}Shift"] = f"{b['max_shift_points']:.0f}"
uw = O["model_b"]["all"]["share_section_weighted"]
M["BUwMeth"], M["BUwProt"] = pc(uw["method"]), pc(uw["protocol"])
M["BNMeth"] = str(O["model_b"]["all"]["n"]["methods"]); M["BNVal"] = f"{O['model_b']['all']['n']['values']:,}"
M["BRatio"] = f"{O['model_b']['all']['share']['protocol'] / O['model_b']['all']['share']['method']:.1f}"
# N2
for setn, p in (("crossed", "Sw"), ("all", "SwX")):
    for k, n in (("single_starts", "Single"), ("best_of_20", "Best"), ("r_seeds", "Rseed"), ("training_seeds", "Train"),
                 ("other_clusterer", "Other"), ("scaling", "Scal")):
        if k in O["n2"][setn]:
            M[f"{p}{n}All"], M[f"{p}{n}Close"] = pc(O["n2"][setn][k]["all"]), pc(O["n2"][setn][k]["close"])
    ss = O["n2"][setn]["single_starts"]; M[f"{p}NPairs"], M[f"{p}NClose"] = f"{ss['n_pairs']:,}", f"{ss['n_close']:,}"
rd = O["n2"]["reading"]
M["SwRatioSingle"], M["SwRatioR"] = f"{rd['ratio_single_printed']:.2f}", f"{rd['ratio_r_printed']:.2f}"     # from the printed (rounded) rates
for setn, p in (("crossed_learned", "SwLn"), ("crossed_no_starmap", "SwNs"), ("crossed", "Sw")):
    for k, n in (("single_starts", "Single"), ("best_of_20", "Best"), ("r_seeds", "Rseed"), ("training_seeds", "Train"), ("training_seeds_start_mean", "TrainMean")):
        for x, s in (("all", "All"), ("close", "Close"), ("far", "Far")):
            M[f"{p}{n}{s}"] = pc(O["n2"][setn][k][x])
M["SwLnNPairs"], M["SwLnNClose"] = (str(O["n2"]["crossed_learned"]["single_starts"][k]) for k in ("n_pairs", "n_close"))
for sub, s in (("all", "All"), ("learned", "Learned")):
    for k, n in (("start", "Start"), ("seed", "Seed"), ("method", "Meth")):
        M[f"ABfive{n}{s}"] = pc(O["model_a"]["gmm_best5"][sub]["share"][k])
oc = O["n2"]["crossed"]["other_clusterer"]["per"]
M["SwOtherCloseLo"] = pc(min(v["close"] for v in oc.values())); M["SwOtherCloseHi"] = pc(max(v["close"] for v in oc.values()))
# N3
T = O["n3"]
for n, w in NUM.items():
    M[f"StK{w}"], M[f"StT{w}"] = f2(T["by_n"][n]["kendall"]), pc(T["by_n"][n]["top1"])
M["StKTrain"], M["StTTrain"] = f2(T["training_seeds"]["kendall"]), pc(T["training_seeds"]["top1"])
M["StNReach"] = str(T["n_reach"]) if T["n_reach"] else "none"
r = T["training_seeds"]["overall_spearman"]
M["RhoTrainLo"], M["RhoTrainMed"], M["RhoTrainHi"] = f2(r["min"]), f2(r["median"]), f2(r["max"])
M["RhoTrainNBelow"] = str(sum(x < 0.8 for x in r["all"])); M["RhoTrainN"] = str(len(r["all"]))
M["RhoTrainZeroOne"] = f2(r["seeds_0_1"])
M["StKTrainLo"], M["StKTrainHi"] = f2(min(T["training_seeds"]["kendall_pairs"])), f2(max(T["training_seeds"]["kendall_pairs"]))
M["StKTwentyLo"], M["StKTwentyHi"] = f2(T["by_n"]["20"]["band"][0]), f2(T["by_n"]["20"]["band"][3])
# item 10 (Supplementary Table S11)
M["SElevenLearned"], M["SElevenNLearned"] = str(O["s11"]["n_above_learned"]), str(O["s11"]["n_learned"])
M["SElevenN"], M["SElevenAbove"] = str(O["s11"]["n"]), str(O["s11"]["n_above"])
M["SElevenZero"], M["SElevenAboveNonzero"], M["SElevenNonzero"] = (str(O["s11"][k]) for k in ("n_zero_seed_sd", "n_above_nonzero", "n_nonzero"))
# N4
if K:
    b = K["bins"]
    M["MkNPairs"], M["MkNIdent"] = f"{K['n_pairs']:,}", str(K["n_identical"])
    M["MkMed"] = f2(K["median_jaccard"])
    for k, n in (("<0.05", "Low"), ("0.05-0.1", "Mid"), (">0.1", "High")):
        if k in b:
            M[f"MkPct{n}"] = f"{100 * b[k]['n'] / K['n_pairs']:.0f}"
            M[f"MkMed{n}"], M[f"MkN{n}"] = f2(b[k]["median"]), str(b[k]["n"])
            M[f"MkQOne{n}"], M[f"MkQThree{n}"] = f2(b[k]["q1"]), f2(b[k]["q3"])
    M["MkRho"] = f2(K["spearman"]["rho"])
    M["MkLayerMed"], M["MkLayerLo"], M["MkLayerHi"] = f2(K["layer_overlap"]["median"]), f2(K["layer_overlap"]["min"]), f2(K["layer_overlap"]["max"])
    M["MkLayerRho"] = f2(K["layer_overlap"]["spearman_with_ari"])
    M["MkAriDiffMed"], M["MkAriDiffMax"] = f2(K["ari_diff"]["median"]), f2(K["ari_diff"]["max"])
    M["MkBinDiff"] = f2(K["bin_median_difference"]) if K["bin_median_difference"] is not None else "--"
    for m, v in K["by_method"].items():
        M[f"MkMed{dict(graphst='Graphst', stagate='Stagate')[m]}"] = f2(v)

assert all(re.fullmatch("[A-Za-z]+", k) for k in M), [k for k in M if not re.fullmatch("[A-Za-z]+", k)]
fix = lambda v: "$-$" + v[1:] if v.startswith("-") else v
open(R("paper_macros_variation.tex"), "w").write("% Numbers of the sources-of-variation section (scripts/variation_macros.py; prefix vn)\n"
                                           + "".join(f"\\newcommand{{\\vn{k}}}{{{fix(v)}}}\n" for k, v in sorted(M.items())))
for k, v in sorted(M.items()):
    print(f"vn{k} = {v}")
