"""Manuscript V7 numbers -> results/paper_macros_v7.tex (prefix \\vy) and rebuilt supplementary tables (no run is repeated):
 (1) exact sign-flip tests, Holm, power, equivalence (results/v7_exact_tests.json from scripts/v7_exact_tests.py);
 (2) Supplementary Table S28 rebuilt (results/supp/v7_paired.tex): per-group effects, the group-weighted estimate with the SAME 95% interval
     as Supplementary Table S6 (one interval set for the primary analysis), exact P and Holm P, dataset-weighted and no-DLPFC estimates
     (from results/v3_paired_effects.json), with lambda in the BANKSY names;
 (3) Supplementary Table S14 rebuilt (results/supp/v7_gain.tex): matched minus default per method, section-weighted mean, sections
     improved, Wilcoxon P with Holm adjustment over the methods, and the group-level estimate (equal weight per group, 95% interval) used
     in the protocol figure, with its exact sign-flip P;
 (4) Supplementary Table S29 rebuilt (results/supp/v7_cs.tex): adds the first single start next to the mean single start and the best
     of 3 and of 20 by likelihood, an all-methods row (group-weighted), and the R mclust seed SD of the same seed-0 embeddings (B4b);
 (5) median over methods of the per-method likelihood-ARI Spearman medians of Supplementary Table S12 (M5);
 (6) breast cancer four-class count at three decimals (M11).
python scripts/v7_numbers.py"""
import itertools, json, os, re
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); R = lambda f: os.path.join(ROOT, "results", f)
M = {}; f3 = lambda x: f"{x:.3f}"; s3 = lambda x: ("$+$" if x >= 0 else "$-$") + f"{abs(x):.3f}"
f2 = lambda x: f"{x:.2f}"
NAMES = {"histar": "HiSTaR", "graphst": "GraphST", "banksy_l0.8": "BANKSY ($\\lambda=0.8$)", "banksy_l0.2": "BANKSY ($\\lambda=0.2$)",
         "spagcn": "SpaGCN", "stagate": "STAGATE", "sedr": "SEDR", "spaceflow": "SpaceFlow", "nichepca": "NichePCA", "ccst": "CCST",
         "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST", "bass": "BASS", "anisost": "AnisoST", "pca_gmm": "PCA", "bayesspace": "BayesSpace",
         "linear_diffusion": "Linear diffusion"}


def signflip(x):
    x = np.asarray(x, float); obs = abs(x.mean()); pats = np.array(list(itertools.product((1, -1), repeat=len(x))))
    return float(np.mean(np.abs((pats * x).mean(1)) >= obs - 1e-12))


def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0.0
    for i, j in enumerate(o):
        run = max(run, min(1.0, (m - i) * p[j])); adj[j] = run
    return adj


# ---- (1) exact tests
E = json.load(open(R("v7_exact_tests.json")))
rows = {r["method"]: r for r in E["rows"]}
M["vyMinPSeven"] = "0.016"; M["vyMinPFour"] = "0.125"
M["vyNSigRaw"] = str(E["n_sig_raw"]); M["vyNSigHolm"] = str(E["n_sig_holm"])
raw = sorted([r for r in E["rows"] if r["p"] < 0.05], key=lambda r: r["p"])
M["vyRawList"] = " and ".join(NAMES[r["method"]] for r in raw) or "none"
M["vyRawP"] = f3(min(r["p"] for r in raw)) if raw else "--"
M["vyMinHolm"] = f2(min(r["p_holm"] for r in E["rows"]))
M["vySdGroups"] = f2(E["sd_median"]); M["vyMde"] = f2(E["mde80"])
M["vyNGroupsThree"] = str(E["n_groups_003"]); M["vyNGroupsFive"] = str(E["n_groups_005"])
M["vyEquivLo"] = str(E["n_equiv_q25"]); M["vyEquivHi"] = str(E["n_equiv_q75"])
b = rows["bass"]; M["vyBassNoDlpfcP"] = f3(b["nodlpfc_p"]); M["vyBassNoDlpfcSigns"] = str(sum(v < 0 for k, v in b["group_effects"].items() if k not in ("Br5292", "Br5595", "Br8100")))
bs = rows["bayesspace"]; M["vyBsLo"] = f"{bs['ci95'][0]:+.4f}".replace("+", "$+$"); M["vyBsGroups"] = str(bs["groups"])
# counts with BayesSpace (4 groups, lower limit just above zero) treated as unresolved
_ab = [r for r in E["rows"] if r["ci95"][0] > 0]
M["vyNBetterResolved"] = str(sum(r["method"] != "bayesspace" for r in _ab)); M["vyNUnresWithBs"] = str(len(E["rows"]) - int(M["vyNBetterResolved"]))

# ---- (2) Supplementary Table S28 (one interval set)
V3 = json.load(open(R("v3_paired_effects.json")))
cols = ["Br5292", "Br5595", "Br8100", "starmap", "merfish", "brca", "stereo"]
gname = {"starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo"}
# V9: an interval limit within 0.0015 of zero is printed to four decimals, as in Supplementary Table S13 (BayesSpace +0.0005 was +0.001 here)
lim = lambda x: f"{x:+.4f}" if abs(x) < 0.0015 else f"{x:+.3f}"
iv = lambda d: f"{d['d']:+.3f} ({lim(d['lo'])}, {lim(d['hi'])})" if d and np.isfinite(d.get("lo", np.nan)) else (f"{d['d']:+.3f}" if d else "n.a.")
with open(R("supp/v7_paired.tex"), "w") as fh:
    fh.write("\\begin{tabular}{l" + "r" * 7 + "lrrll}\\toprule\nMethod & " + " & ".join(gname.get(c, c) for c in cols)
             + " & Group-weighted (95\\% interval) & $P$ & $P_\\mathrm{Holm}$ & Dataset-weighted & No DLPFC \\\\\\midrule\n")
    for r in sorted(E["rows"], key=lambda r: -r["delta"]):
        c = V3["comparisons"].get(r["method"], {})
        ge = r["group_effects"]
        fh.write(NAMES[r["method"]] + " & " + " & ".join(f"{ge[x]:+.3f}" if x in ge else "n.a." for x in cols)
                 + f" & {r['delta']:+.3f} ({lim(r['ci95'][0])}, {lim(r['ci95'][1])}) & {r['p']:.3f} & {r['p_holm']:.3f} & "
                 + iv(c.get("dataset_weighted")) + " & " + iv(c.get("no_dlpfc")) + " \\\\\n")
    fh.write("\\bottomrule\\end{tabular}\n")

# ---- (3) Supplementary Table S14 (matched minus default)
src = open(os.path.join(HERE, "stats_cluster_aware.py")).read()
ns = {"__file__": os.path.join(HERE, "stats_cluster_aware.py"), "__name__": "stats_v7n"}
os.environ.pop("STATS_EXCLUDE", None); os.environ.pop("STATS_SOURCE", None)
exec(compile(src[:src.index("test_sec = SEC[")], "stats_cluster_aware.py", "exec"), ns)
SEC, series, ROB, STD, LABEL = ns["SEC"], ns["series"], ns["ROB"], ns["STD"], ns["LABEL"]
GROUP = {(d, s): c for d, s, c in zip(SEC.dataset, SEC.slice, SEC.cluster)}
mm = V3["matched_minus_default"]; g_rows = []
for m in mm:
    a_, b_ = series(STD[m] if m != "linear_diffusion" else "linear_diffusion_single_gmm"), series(ROB[m])
    d = {k: b_[k] - a_[k] for k in a_ if k in b_}
    v = np.array(list(d.values()))
    p_w = float(wilcoxon(v).pvalue) if np.any(v != 0) else 1.0
    pg = mm[m]["per_group"]; gw = mm[m]["group_weighted"]
    g_rows.append(dict(m=m, mean=float(v.mean()), up=int((v > 0).sum()), n=len(v), p=p_w, gw=gw, p_sf=signflip(list(pg.values())),
                       ng_up=sum(x > 0 for x in pg.values()), ng=len(pg)))
for r, a in zip(g_rows, holm([r["p"] for r in g_rows])):
    r["p_holm"] = float(a)
with open(R("supp/v7_gain.tex"), "w") as fh:
    fh.write("\\begin{tabular}{lrrrrlrr}\\toprule\nMethod & \\shortstack{Mean change\\\\(sections)} & \\shortstack{Sections\\\\higher} & \\shortstack{Wilcoxon\\\\$P$} & "
             "\\shortstack{Wilcoxon\\\\$P_\\mathrm{Holm}$} & \\shortstack{Group-level change\\\\(95\\% interval)} & \\shortstack{Groups\\\\higher} & \\shortstack{Sign-flip\\\\$P$} \\\\\\midrule\n")
    for r in sorted(g_rows, key=lambda r: -r["gw"]["d"]):
        fh.write(f"{NAMES.get(r['m'], r['m'])} & {r['mean']:+.3f} & {r['up']}/{r['n']} & {r['p']:.3f} & {r['p_holm']:.3f} & "
                 f"{r['gw']['d']:+.3f} ({r['gw']['lo']:+.3f}, {r['gw']['hi']:+.3f}) & {r['ng_up']}/{r['ng']} & {r['p_sf']:.3f} \\\\\n")
    fh.write("\\bottomrule\\end{tabular}\n")
M["vyGainHolmSig"] = str(sum(r["p_holm"] < 0.05 for r in g_rows)); M["vyGainNMeth"] = str(len(g_rows))
M["vyGainRawSig"] = str(sum(r["p"] < 0.05 for r in g_rows))
M["vyGainSedrLo"] = f"{mm['sedr']['group_weighted']['lo']:+.2f}".replace("-", "$-$")

# ---- (4) Supplementary Table S29 with the first start, all-methods row, R mclust seed SD (B4b)
cs = pd.DataFrame(json.load(open(R("cs_summary.json")))["rows"] if isinstance(json.load(open(R("cs_summary.json"))), dict) and "rows" in json.load(open(R("cs_summary.json"))) else json.load(open(R("cs_summary.json"))))
mc = pd.concat([pd.read_csv(f) for f in sorted(__import__("glob").glob(R("mclust_seed_g*.csv")))], ignore_index=True)
mc = mc[mc.kind == "seed"]; mc["slice"] = mc["slice"].astype(str)
msd = mc.groupby(["dataset", "slice", "method"]).ARI.std(ddof=1)
cs["section"] = cs["section"].astype(str)
cs["mclust_sd"] = [msd.get((d, s, m), np.nan) for d, s, m in zip(cs.dataset, cs.section, cs.method)]
LEARNED = ["histar", "graphst", "stagate", "spaceflow"]
with open(R("supp/v7_cs.tex"), "w") as fh:
    fh.write("\\begin{tabular}{llrrrrrrrrr}\\toprule\nClusterer & Method & \\shortstack{Mean single\\\\start} & \\shortstack{First\\\\start} & \\shortstack{Best of 3\\\\(likelihood)} & "
             "\\shortstack{Best of 20\\\\(likelihood)} & \\shortstack{Within SD\\\\(starts)} & \\shortstack{Within\\\\range} & \\shortstack{Between SD\\\\(seeds, corr.)} & "
             "\\shortstack{R mclust SD\\\\(10 R seeds)} \\\\\\midrule\n")
    for cl in ("gmm", "kmeans"):
        x = cs[cs.clusterer == cl]
        pm = x.groupby("method")[["mean_ari", "select_1", "select_3", "select_20", "within_sd", "within_range", "between_sd_corrected", "mclust_sd"]].mean()
        for m in pm.sort_values("mean_ari", ascending=False).index:
            q = pm.loc[m]
            fh.write(f"{'GMM' if cl == 'gmm' else '$k$-means'} & {NAMES.get(m, m)} & " + " & ".join(f3(q[c]) for c in ["mean_ari", "select_1", "select_3", "select_20", "within_sd", "within_range", "between_sd_corrected"])
                     + " & " + (f3(q["mclust_sd"]) if cl == "gmm" and np.isfinite(q["mclust_sd"]) else "") + " \\\\\n")
        gq = x.groupby("group")[["mean_ari", "select_1", "select_3", "select_20", "within_sd", "within_range", "between_sd_corrected", "mclust_sd"]].mean().mean()
        fh.write(f"{'GMM' if cl == 'gmm' else '$k$-means'} & \\emph{{All (group-weighted)}} & " + " & ".join(f3(gq[c]) for c in ["mean_ari", "select_1", "select_3", "select_20", "within_sd", "within_range", "between_sd_corrected"])
                 + " & " + (f3(gq["mclust_sd"]) if cl == "gmm" else "") + " \\\\\n" + ("\\midrule\n" if cl == "gmm" else ""))
    fh.write("\\bottomrule\\end{tabular}\n")
g = cs[cs.clusterer == "gmm"]; pmg = g.groupby("method").mean(numeric_only=True)
for m, k in (("histar", "Histar"), ("linear_diffusion", "Lin"), ("pca_gmm", "Pca")):
    M[f"vyBestTwentyMinusMean{k}"] = s3(pmg.loc[m, "select_20"] - pmg.loc[m, "mean_ari"])
gw = g.groupby("group").mean(numeric_only=True).mean()
M["vyMeanSingleAll"] = f3(gw["mean_ari"])
M["vyMclustSdLearned"] = f3(g[g.method.isin(LEARNED)].groupby("method").mclust_sd.mean().mean())
M["vyMclustSdAll"] = f3(g.groupby("group").mclust_sd.mean().mean())
M["vyMclustSdN"] = str(int(g.drop_duplicates(["section", "method"]).mclust_sd.notna().sum()))

# ---- (5) likelihood-ARI: median over methods of the per-method medians in Supplementary Table S12
lot = open(R("supp/lottery.tex")).read().split("\\midrule")[1].split("\\bottomrule")[0]
vals = [[float(v.replace("$", "").replace("\\ensuremath{-}", "-")) for v in l.split("&")[-5:]] for l in lot.strip().split("\\\\") if l.strip()]
med = np.median(np.array(vals), axis=0)
for k, v in zip(("Dlpfc", "Starmap", "Merfish", "Brca", "Stereo"), med):
    M[f"vyRhoMed{k}"] = ("$-$" if v < 0 else "") + f"{abs(v):.2f}"
M["vyRhoNMeth"] = str(len(vals))

# ---- (6) breast four classes, at three decimals as printed in Supplementary Table S19
bc = json.load(open(R("brca_coarse.json"))); v4 = [round(r["ARI_k4"], 3) for r in bc.values()]
M["vyBrcaNear"] = str(sum(0.18 <= x <= 0.21 for x in v4)); M["vyBrcaN"] = str(len(v4))

# ---- (7) labels drawn by a benchmarked method's authors (STARmap, MERFISH) or made by clustering (Stereo-seq) left out together
#      (T9/T55; STATS_EXCLUDE=starmap,merfish,stereo scripts/stats_cluster_aware.py -> stats_cluster_aware_drop_merfish_starmap_stereo.json)
NL = json.load(open(R("stats_cluster_aware_drop_merfish_starmap_stereo.json")))
rob = [v for v in NL["comparisons"].values() if v["protocol"] == "robust"]
# V9: BayesSpace (Visium only) is counted as unresolved in every analysis, as in the primary one
rob = [dict(v, category="unresolved", note="unresolved (Visium only)") if "bayes" in v["method"].lower() else v for v in rob]
M["vyNoLabBetter"] = str(sum(v["category"] == "baseline_better" for v in rob)); M["vyNoLabTot"] = str(len(rob))
M["vyNoLabUnres"] = str(sum(v["category"] == "unresolved" for v in rob)); M["vyNoLabWorse"] = str(sum(v["category"] == "baseline_worse" for v in rob))
M["vyNoLabList"] = ", ".join(v["method"].replace("λ=", "$\\lambda=$") for v in sorted(rob, key=lambda v: -v["delta"]) if v["category"] == "baseline_better")
M["vyNoLabPBestLin"] = f2(NL["ranking"]["Linear diffusion"]["p_best"])
with open(R("supp/v7_stats_nolab.tex"), "w") as fh:
    fh.write("\\begin{tabular}{lrlrrl}\\toprule\nMethod & $\\Delta$ & 95\\% interval & DLPFC & Breast & Verdict \\\\\\midrule\n")
    for v in sorted(rob, key=lambda v: -v["delta"]):
        fh.write(f"{v['method'].replace('λ=', '$\\lambda=$')} & {v['delta']:+.3f} & ({v['ci95'][0]:+.3f}, {v['ci95'][1]:+.3f}) & {v['per_dataset'].get('dlpfc', float('nan')):+.3f} & "
                 f"{v['per_dataset'].get('brca', float('nan')):+.3f} & {v.get('note') or v['category'].replace('baseline_better', 'interval above zero').replace('baseline_worse', 'interval below zero').replace('_', ' ')} \\\\\n")
    fh.write("\\bottomrule\\end{tabular}\n")

# ---- (8) added methods: collapsed runs and cluster balance (B5, first part)
d_ = {}
for f in ("review_runs_deepmed2.jsonl", "review_runs_d3d4_deepmed2.jsonl"):
    for l in open(R(f)):
        r = json.loads(l); d_[r["id"]] = r
ADD = ("cellcharter", "mender", "spatialpca", "precast", "drsc", "novae")
okr = [r for r in d_.values() if r["status"] == "ok" and r["method"] in ADD]
M["vyAddRuns"] = str(len(okr)); M["vyAddCollapsed"] = str(sum((r.get("k_found") or 99) <= 2 for r in okr))
def share(r):
    f = R(f"review_runs/{r['id']}.npz")
    if not os.path.exists(f):
        return None
    lab = np.load(f, allow_pickle=True)["labels"]
    lab = lab[lab >= 0] if lab.dtype.kind in "iu" else lab   # V9: label -1 = left without a label by the method's own filter, not a cluster
    _, c = np.unique(lab, return_counts=True); return c.max() / c.sum()
sp = {}
for r in okr:
    if r["method"] == "spatialpca":
        sp.setdefault(r["dataset"], []).append(share(r))
M["vySpcaShareMerfish"] = f"{100 * np.median(sp['merfish']):.0f}"; M["vySpcaShareStereo"] = f"{100 * np.median(sp['stereo']):.0f}"
M["vySpcaShareDlpfc"] = f"{100 * np.median(sp['dlpfc']):.0f}"
M["vySpcaShareBaristaLo"] = f"{100 * min(sp['baristaseq']):.0f}"; M["vySpcaShareBaristaHi"] = f"{100 * max(sp['baristaseq']):.0f}"
_un = [r["extra"]["n_unassigned"] / r["n_obs"] for r in okr if r["method"] == "spatialpca" and r["dataset"] == "baristaseq"]
M["vySpcaUnlabBaristaLo"] = f"{100 * min(_un):.0f}"; M["vySpcaUnlabBaristaHi"] = f"{100 * max(_un):.0f}"

# ---- (9) Supplementary Table S35 (BayesSpace square lattice, two Stereo-seq sections): rank of linear diffusion and PCA (B7 text)
st = [l.split("&") for l in open(R("supp/v5_bayesspace_st.tex")).read().split("\\midrule")[1].split("\\bottomrule")[0].strip().split("\\\\") if l.strip()]
names_st = [x[0].strip() for x in st]; mean_st = [float(x[-1]) for x in st]
M["vyStLinRank"] = str(names_st.index("Linear diffusion") + 1); M["vyStN"] = str(len(names_st))
M["vyStPca"] = f3(mean_st[names_st.index("PCA")]); M["vyStPcaRank"] = str(names_st.index("PCA") + 1)

with open(R("paper_macros_v7.tex"), "w") as fh:
    fh.write("% generated by scripts/v7_numbers.py\n")
    for k, v in sorted(M.items()):
        assert re.fullmatch(r"[A-Za-z]+", k), k
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(json.dumps(M, indent=0))

# typographic minus in the rebuilt tables (numbers written with a hyphen by the f-strings above)
# Supplementary Table (Cavity): v3_cavity.tex with display names
_cav = R("supp/v3_cavity.tex")
if os.path.exists(_cav):
    _t = open(_cav).read()
    for _k, _v in {"spatial mgcn": "Spatial-MGCN", "linear diffusion": "Linear diffusion", "banksy l0.2": "BANKSY ($\\lambda=0.2$)",
                   "banksy l0.8": "BANKSY ($\\lambda=0.8$)", "pca gmm": "PCA", "spagcn": "SpaGCN", "graphst": "GraphST", "nichepca": "NichePCA",
                   "anisost": "AnisoST", "bass": "BASS", "deepst": "DeepST", "spaceflow": "SpaceFlow", "stagate": "STAGATE", "histar": "HiSTaR",
                   "ccst": "CCST", "sedr": "SEDR"}.items():
        _t = re.sub(r"(?m)^" + re.escape(_k) + r" &", lambda m_: _v + " &", _t)
    open(R("supp/v7_cavity.tex"), "w").write(_t.replace("% ", "% V7 copy with display names of ", 1))
for f in ("v7_gain.tex", "v7_paired.tex", "v7_cs.tex", "v7_exact.tex", "v7_stats_nolab.tex", "v7_cavity.tex"):
    p_ = R("supp/" + f)
    if os.path.exists(p_):
        t_ = open(p_).read()
        open(p_, "w").write(re.sub(r"(?<![\w$])-(\d)", r"$-$\1", t_))
