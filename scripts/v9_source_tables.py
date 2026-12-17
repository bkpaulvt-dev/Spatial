"""Manuscript V9 (co-author review of V8): source tables for main-text numbers that had none.
  results/supp/v9_src_loo.tex   leave-one-dataset-out comparisons (counts \\nDrop*, \\vtNBetterN, \\vtNWorseN)
  results/supp/v9_src_stop.tex  Spatial-MGCN label-free stopping rules by dataset (\\rvAnine*)
  results/supp/v9_src_sim.tex   simulation: mean ARI of every method in every setting and the diffusion-minus-PCA difference (\\rvSim*)
BayesSpace (Visium only) is counted as unresolved, as in every other analysis.   python scripts/v9_source_tables.py"""
import csv, json, math, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = lambda *p: os.path.join(ROOT, "results", *p)
NAME = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "graphst": "GraphST", "stagate": "STAGATE",
        "sedr": "SEDR", "spaceflow": "SpaceFlow", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST", "bass": "BASS",
        "banksy_l0.2": "BANKSY ($\\lambda=0.2$)", "banksy_l0.8": "BANKSY ($\\lambda=0.8$)", "nichepca": "NichePCA", "spagcn": "SpaGCN",
        "bayesspace": "BayesSpace"}
tex = lambda x: x.replace("λ=", "$\\lambda=$")
m3 = lambda x: ("0.000" if f"{x:+.3f}" in ("+0.000", "-0.000") else f"{x:+.3f}").replace("-", "$-$")   # the drop files store three decimals; a limit stored as -0.0 is printed 0.000


def verdict(meth, cat):
    if "bayes" in meth.lower():
        return "u*"
    return {"baseline_better": "+", "unresolved": "u", "baseline_worse": "$-$"}.get(cat, cat)


# (1) leave one dataset out
cols = [("starmap", "STARmap"), ("merfish", "MERFISH"), ("brca", "Breast cancer"), ("stereo", "Stereo-seq")]
drop = {}
for d, _ in cols:
    j = json.load(open(R(f"stats_cluster_aware_drop_{d}.json")))
    drop[d] = {v["method"]: v for v in j["comparisons"].values() if v["protocol"] == "robust"}
pe = json.load(open(R("v3_paired_effects.json")))["comparisons"]
nod = {c["label"]: c["no_dlpfc"] for c in pe.values()}
full = {v["method"]: v for v in json.load(open(R("stats_cluster_aware.json")))["comparisons"].values() if v["protocol"] == "robust"}
meths = sorted(full, key=lambda m: -full[m]["delta"])
cnt = {d: 0 for d, _ in cols}; cntN = {"+": 0, "$-$": 0}
with open(R("supp", "v9_src_loo.tex"), "w") as fh:
    fh.write("\\begin{tabular}{l" + "rl" * (len(cols) + 1) + "}\\toprule\n& \\multicolumn{" + str(2 * (len(cols) + 1)) + "}{c}{Dataset left out} \\\\\n")
    fh.write("Method & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{n}}}" for _, n in cols) + " & \\multicolumn{2}{c}{DLPFC (four groups left)} \\\\\\midrule\n")
    for m in meths:
        cells = []
        for d, _ in cols:
            v = drop[d][m]; vd = verdict(m, v["category"]); cnt[d] += vd == "+"
            cells += [f"{m3(v['delta'])} ({m3(v['ci95'][0])}, {m3(v['ci95'][1])})", vd]
        n = nod.get(m)
        if n is None or n["units"] < 2 or (isinstance(n["lo"], float) and math.isnan(n["lo"])):
            cells += ["n.a. (one group)" if n is not None else "n.a.", ""]
        else:
            vd = {"LD better": "+", "LD worse": "$-$"}.get(n["verdict"], "u"); cntN[vd] = cntN.get(vd, 0) + 1
            cells += [f"{m3(n['d'])} ({m3(n['lo'])}, {m3(n['hi'])})", vd]
        fh.write(f"{tex(m)} & " + " & ".join(cells) + " \\\\\n")
    fh.write("\\midrule\\emph{Interval above zero (+)} & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{cnt[d]} of {len(meths)}}}" for d, _ in cols)
             + f" & \\multicolumn{{2}}{{c}}{{{cntN['+']} (interval below zero: {cntN['$-$']})}} \\\\\n\\bottomrule\\end{{tabular}}\n")
print("leave-one-out counts", cnt, "no DLPFC", cntN)

# (2) Spatial-MGCN stopping rules
rows = [r for r in csv.DictReader(open(R("review_a9_table.csv"))) if r["status"] == "ok"]
DS = [("dlpfc", "DLPFC"), ("starmap", "STARmap"), ("merfish", "MERFISH"), ("brca", "Breast cancer"), ("stereo", "Stereo-seq")]
KEYS = [("ARI_F", "Default epoch"), ("ARI_P", "Loss plateau"), ("ARI_L", "Final epoch"), ("ARI_existing_label_selected", "Label-selected epoch")]
secmean = {}
for r in rows:
    secmean.setdefault((r["dataset"], r["section"]), []).append(r)
with open(R("supp", "v9_src_stop.tex"), "w") as fh:
    fh.write("\\begin{tabular}{lrr" + "r" * len(KEYS) + "}\\toprule\nDataset & Sections & Runs & " + " & ".join(n for _, n in KEYS) + " \\\\\\midrule\n")
    allsec = []
    for d, dn in DS:
        secs = [(k, v) for k, v in secmean.items() if k[0] == d]
        if not secs:
            continue
        means = {key: sum(sum(float(x[key]) for x in v) / len(v) for _, v in secs) / len(secs) for key, _ in KEYS}
        allsec += [{key: sum(float(x[key]) for x in v) / len(v) for key, _ in KEYS} for _, v in secs]
        fh.write(f"{dn} & {len(secs)} & {sum(len(v) for _, v in secs)} & " + " & ".join(f"{means[k]:.3f}" for k, _ in KEYS) + " \\\\\n")
    fh.write("\\midrule\\emph{Mean over sections} & " + f"{len(allsec)} & {len(rows)} & "
             + " & ".join(f"{sum(s[k] for s in allsec) / len(allsec):.3f}" for k, _ in KEYS) + " \\\\\n\\bottomrule\\end{tabular}\n")
print("stopping rules: sections", len(allsec), {k: round(sum(s[k] for s in allsec) / len(allsec), 3) for k, _ in KEYS})

# (3) simulation
SET = [("A", "1"), ("A", "2"), ("A", "4"), ("A", "7"), ("B", "3"), ("B", "5"), ("B", "8"), ("B", "12"), ("B", "20")]
ari = {}; design = {}
for r in csv.DictReader(open(R("newdata_sim_ari_table.csv"))):
    ari[(r["method"], r["geometry"], r["param"])] = float(r["ari_mean"]); design[r["method"]] = "full" if r["design"].startswith("full") else "reduced"
delta = {(r["geometry"], r["param"]): r for r in csv.DictReader(open(R("newdata_sim_delta.csv")))}
order = sorted(design, key=lambda m: (design[m] != "full", m != "linear_diffusion", m != "pca_gmm", NAME.get(m, m)))
with open(R("supp", "v9_src_sim.tex"), "w") as fh:
    fh.write("\\begin{tabular}{ll" + "r" * len(SET) + "}\\toprule\n& & \\multicolumn{4}{c}{Bands, repeats $m$} & \\multicolumn{5}{c}{Random blocks, side $w$} \\\\\n")
    fh.write("Method & Design & " + " & ".join(p for _, p in SET) + " \\\\\\midrule\n")
    for m in order:
        fh.write(f"{NAME.get(m, m)} & {design[m]} & " + " & ".join(f"{ari[(m, g, p)]:.3f}" if (m, g, p) in ari else "--" for g, p in SET) + " \\\\\n")
    fh.write("\\midrule\\emph{Linear diffusion $-$ PCA} & full & " + " & ".join(m3(float(delta[(g, p)]["delta"])) for g, p in SET) + " \\\\\n")
    fh.write("\\emph{95\\% interval} & & " + " & ".join(f"\\scriptsize({m3(float(delta[(g, p)]['ci_low']))}, {m3(float(delta[(g, p)]['ci_high']))})" for g, p in SET)
             + " \\\\\n\\bottomrule\\end{tabular}\n")
print("simulation methods", len(order))

# (4) R mclust: full-data fit outside the range of the ten seeded fits (embeddings with more than 2000 observations)
import glob
import pandas as pd
MS = pd.concat([pd.read_csv(f) for f in glob.glob(R("mclust_seed_g*.csv"))], ignore_index=True); MS["slice"] = MS["slice"].astype(str)
MS = MS.drop_duplicates(["dataset", "slice", "method", "kind", "rep"])   # V11 item 1: 5 embeddings were run by two workers (identical rows)
sd_ = MS[MS.kind == "seed"].groupby(["dataset", "method", "slice", "n"]).ARI.agg(["min", "max", "mean"]).reset_index()
fu = MS[MS.kind == "full"][["dataset", "method", "slice", "ARI"]].rename(columns={"ARI": "full"})
bg = sd_.merge(fu, on=["dataset", "method", "slice"], how="left"); bg = bg[bg.n > 2000]
bg["outside"] = (bg.full < bg["min"] - 1e-9) | (bg.full > bg["max"] + 1e-9)
with open(R("supp", "v9_src_mclust.tex"), "w") as fh:
    fh.write("\\begin{tabular}{lrrrr}\\toprule\nDataset & Embeddings & \\shortstack{Full-data fit outside\\\\the ten seeded fits} & Share & \\shortstack{Mean range of\\\\the seeded fits} \\\\\\midrule\n")
    for ds, g in bg.groupby("dataset", sort=False):
        fh.write(f"{ {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast cancer", "stereo": "Stereo-seq"}.get(ds, ds)} & {len(g)} & {int(g.outside.sum())} & {100 * g.outside.mean():.0f}\\% & {(g['max'] - g['min']).mean():.2f} \\\\\n")
    fh.write(f"\\midrule\\emph{{All}} & {len(bg)} & {int(bg.outside.sum())} & {100 * bg.outside.mean():.0f}\\% & {(bg['max'] - bg['min']).mean():.2f} \\\\\n\\bottomrule\\end{{tabular}}\n")
print("mclust outside", int(bg.outside.sum()), "of", len(bg), f"{100 * bg.outside.mean():.0f}%")

# (5) k-means versus Gaussian mixture order on the seven crossed-design sections (Spearman of the method means per section)
t = pd.DataFrame(json.load(open(R("cs_summary.json"))))
with open(R("supp", "v9_src_kmeans.tex"), "w") as fh:
    fh.write("\\begin{tabular}{llrrrr}\\toprule\nDataset & Section & Methods & \\shortstack{Spearman, GMM vs\\\\$k$-means order} & \\shortstack{First by\\\\GMM} & \\shortstack{First by\\\\$k$-means} \\\\\\midrule\n")
    for ds in ("dlpfc", "starmap", "merfish", "brca", "stereo"):
        x = t[t.dataset == ds]
        for s in x.section.unique():
            g = x[(x.clusterer == "gmm") & (x.section == s)].set_index("method").mean_ari; k = x[(x.clusterer == "kmeans") & (x.section == s)].set_index("method").mean_ari
            rho = g.rank().corr(k.rank())
            fh.write(f"{ {'dlpfc': 'DLPFC', 'starmap': 'STARmap', 'merfish': 'MERFISH', 'brca': 'Breast cancer', 'stereo': 'Stereo-seq'}[ds]} & {("Bregma " + str(s)).replace("-", "$-$") if ds == "merfish" else str(s).replace("_", " ")} & {len(g)} & {rho:.2f} & {NAME.get(g.idxmax(), g.idxmax())} & {NAME.get(k.idxmax(), k.idxmax())} \\\\\n")
    fh.write("\\bottomrule\\end{tabular}\n")
print("k-means table written")

# (6) added methods: finished and failed runs, smallest number of clusters, share of the largest cluster, cells the method left without a label
import numpy as np
DSN = {"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "breast cancer", "stereo": "Stereo-seq", "allenmerfish": "whole-brain MERFISH",
       "baristaseq": "BaristaSeq", "osmfish": "osmFISH"}
d_, att = {}, {}
for f in ("review_runs_deepmed2.jsonl", "review_runs_d3d4_deepmed2.jsonl"):
    for l in open(R(f)):
        r = json.loads(l); d_[r["id"]] = r; att.setdefault(r["id"], []).append(r["status"])
ADD = [("cellcharter", "CellCharter"), ("mender", "MENDER"), ("spatialpca", "SpatialPCA"), ("precast", "PRECAST"), ("drsc", "DR-SC"), ("novae", "Novae")]
tot_ok, notes = 0, {}
with open(R("supp", "v9_src_collapse.tex"), "w") as fh:
    fh.write("\\begin{tabular}{lrlrrrrl}\\toprule\nMethod & \\shortstack{Finished\\\\runs} & \\shortstack[l]{Did not finish\\\\(dataset)} & \\shortstack{Failed once,\\\\then finished} & "
             "\\shortstack{Fewest clusters\\\\(labelled cells)} & \\shortstack{Largest cluster,\\\\median share} & \\shortstack{Largest cluster,\\\\maximum share} & \\shortstack[l]{Cells left without a label\\\\(maximum share, dataset)} \\\\\\midrule\n")
    for m, nm in ADD:
        rs = [r for r in d_.values() if r["method"] == m]; ok = [r for r in rs if r["status"] == "ok"]; bad = [r for r in rs if r["status"] != "ok"]; tot_ok += len(ok)
        retry = [r for r in ok if "error" in att[r["id"]] or any(a != "ok" for a in att[r["id"]][:-1])]
        sh, kmin, un = [], 99, (0.0, "")
        for r in ok:
            f = R("review_runs", r["id"] + ".npz")
            if os.path.exists(f):
                lab = np.load(f, allow_pickle=True)["labels"]; lab = lab[lab >= 0] if lab.dtype.kind in "iu" else lab
                _, c = np.unique(lab, return_counts=True); sh.append(c.max() / c.sum()); kmin = min(kmin, len(c))
            u = (r.get("extra") or {}).get("n_unassigned", 0) / r["n_obs"]
            if u > un[0]: un = (u, DSN.get(r["dataset"], r["dataset"]))
        fails = ", ".join(sorted({f"{DSN.get(r['dataset'], r['dataset'])}" for r in bad}))
        rt = ", ".join(sorted({f"{DSN.get(r['dataset'], r['dataset'])}" for r in retry}))
        notes[m] = dict(ok=len(ok), bad=len(bad), retry=len(retry), kmin=kmin, umax=un[0], uds=un[1])
        fh.write(f"{nm} & {len(ok)} & {len(bad)}{' (' + fails + ')' if fails else ''} & {len(retry)}{' (' + rt + ')' if rt else ''} & {kmin} & {100 * np.median(sh):.0f}\\% & {100 * max(sh):.0f}\\% & "
                 f"{100 * un[0]:.0f}\\%{' (' + un[1] + ')' if un[0] > 0 else ''} \\\\\n")
    fh.write("\\bottomrule\\end{tabular}\n")
print("added-method finished runs", tot_ok, notes)

# (7) Allen MERFISH job outcomes with display names (V8 Supplementary Table S27 showed code names)
_N = {"anisost": "AnisoST", "banksy\\_l0.2": "BANKSY ($\\lambda=0.2$)", "banksy\\_l0.8": "BANKSY ($\\lambda=0.8$)", "bass": "BASS", "ccst": "CCST", "deepst": "DeepST",
      "graphst": "GraphST", "histar": "HiSTaR", "linear\\_diffusion": "Linear diffusion", "nichepca": "NichePCA", "pca\\_gmm": "PCA", "sedr": "SEDR",
      "spaceflow": "SpaceFlow", "spagcn": "SpaGCN", "spatial\\_mgcn": "Spatial-MGCN", "stagate": "STAGATE"}
_out = ["% Manuscript V9: copy of v3_allen_completion.tex with display names of the methods (written by scripts/v9_source_tables.py)"]
for _l in open(R("supp", "v3_allen_completion.tex")).read().splitlines():
    _k = _l.split(" & ")[0]
    _out.append(_l.replace(_k, _N[_k], 1) if _k in _N else _l)
open(R("supp", "v9_allen_completion.tex"), "w").write("\n".join(_out) + "\n")
