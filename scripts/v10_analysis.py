"""Manuscript V10: numbers, source tables and checks requested by the co-author on 11 Dec 2026 (macros prefix vu).

Part 1 (no new computation): checks of numbers written into the text on Overleaf, the S8 recount on the 294 embeddings of the
R mclust seed experiment, the result without the development sections, CellCharter's whole-brain value, and source tables for the
matched values of the added methods and the whole-brain sections.
Part 2 (after scripts/v10_run_all.sh): the unscaled re-clustering (docs/plans/plan_v10_unscaled_recluster.md); see b1_unscaled().

    python scripts/v10_analysis.py            -> results/v10_numbers.json (read by scripts/v10_numbers.py), results/supp/v10_*.tex
"""
import json, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
R = lambda *p: os.path.join(ROOT, "results", *p)
OUT = {}                                     # macro name (without prefix) -> printed value
LAB = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "banksy_l0.2": "BANKSY $\\lambda=0.2$",
       "banksy_l0.8": "BANKSY $\\lambda=0.8$", "nichepca": "NichePCA", "histar": "HiSTaR", "graphst": "GraphST", "stagate": "STAGATE",
       "spaceflow": "SpaceFlow", "sedr": "SEDR", "deepst": "DeepST", "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "bass": "BASS",
       "cellcharter": "CellCharter", "mender": "MENDER", "spatialpca": "SpatialPCA", "precast": "PRECAST", "drsc": "DR-SC"}
f3 = lambda x: f"{x:.3f}"
s3 = lambda x: ("+" if x >= 0 else "$-$") + f"{abs(x):.3f}"
half = lambda x, d=3: f"{np.floor(x * 10 ** d + 0.5) / 10 ** d:.{d}f}"       # half-up rounding for values with a 5 in the next digit


def wb_means():
    """Whole-brain MERFISH: per-method, per-section mean over seeds, own and matched clustering, at full precision. Same records as
    scripts/v9_added_matched.py (newest record per id; review runs without r5__); that script rounds section means to four decimals
    before averaging, which moves some fourth decimals (CellCharter matched 0.4328 there, 0.4327 here)."""
    def newest(path, keep=lambda r: True):
        d = {}
        for l in open(path):
            try:
                r = json.loads(l)
            except Exception:
                continue
            if keep(r):
                d[r["id"]] = r
        return d
    nd = newest(R("newdata_runs_deepmed2.jsonl"))
    rv = newest(R("review_runs_deepmed2.jsonl"), lambda r: not r["method"].startswith("r5__")); rv.update(newest(R("review_runs_d3d4_deepmed2.jsonl")))
    wb = {}
    for r in list(nd.values()) + list(rv.values()):
        if r.get("dataset") != "allenmerfish" or r.get("status") != "ok":
            continue
        w = wb.setdefault(r["method"], {"own": {}, "matched": {}, "n_diff": 0, "n": 0}); s = str(r["section"])
        w["own"].setdefault(s, []).append(r["metrics"]["ARI"]); w["n"] += 1
        if isinstance(r.get("metrics_matched"), dict):
            w["matched"].setdefault(s, []).append(r["metrics_matched"]["ARI"])
            w["n_diff"] += abs(r["metrics"]["ARI"] - r["metrics_matched"]["ARI"]) > 1e-4
    out = {}
    for m, w in wb.items():
        out[m] = {"n": w["n"], "n_diff": w["n_diff"]}
        for proto in ("own", "matched"):
            if w[proto]:
                sec = {s: float(np.mean(v)) for s, v in w[proto].items()}
                out[m][proto] = {"sections": sec, "mean": float(np.mean(list(sec.values()))), "median": float(np.median(list(sec.values())))}
    return out


def coauthor_checks():
    """Numbers the co-author wrote into main.tex on Overleaf (c8c16b6, 0e69e85): recomputed here and printed as macros."""
    # (1) 20-start protocol SD (Run 2) against the training-seed SD, the four learned methods of the crossed design
    b4 = json.load(open(R("v9_b4a", "summary.json")))["per_method"]
    learned = ["histar", "spaceflow", "stagate", "graphst"]
    btw = {}
    mac = open(R("paper_macros_v3c.tex")).read()
    for m, k in (("histar", "Histar"), ("spaceflow", "Spaceflow"), ("stagate", "Stagate"), ("graphst", "Graphst")):
        btw[m] = float(re.search(r"\\newcommand\{\\vcB" + k + r"\}\{([0-9.]+)\}", mac).group(1))
        OUT[f"ProtoSd{k}"] = f3(b4[m]["proto_sd"]); OUT[f"BetweenSd{k}"] = f"{btw[m]:.3f}"
    OUT["ProtoSdLearned"] = f3(np.mean([b4[m]["proto_sd"] for m in learned]))
    OUT["BetweenSdLearned"] = re.search(r"\\newcommand\{\\vcBLearned\}\{([0-9.]+)\}", mac).group(1)
    # (2) best-likelihood fit minus the mean single start (Supplementary Table S8), as make_supplement.py computes it
    L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
    bll = pd.DataFrame([dict(method=r["method"], bll=r["ARI_bestll"] - np.mean([f["ARI"] for f in r["fits"]])) for r in L]).groupby("method").bll.mean()
    OUT["BllNUp"] = str(int((bll > 0).sum())); OUT["BllN"] = str(len(bll))
    for m, k in (("linear_diffusion", "Lin"), ("ccst", "Ccst"), ("spatial_mgcn", "Mgcn"), ("deepst", "Deepst")):
        OUT[f"Bll{k}"] = f3(abs(bll[m]))
    # (3) V9 Run 1, z-scored input: agreement among the four other clusterings and the drop from z-scoring (benchmark mixture)
    S = json.load(open(R("v9_b1", "summary.json")))
    pair = [v for k, v in S["spearman"].items() if "gmm_raw" not in k]
    OUT["ZPairRhoLo"], OUT["ZPairRhoHi"] = f"{min(pair):.2f}", f"{max(pair):.2f}"
    drop = {m: S["means"]["gmm_raw"][m] - S["means"]["gmm_z"][m] for m in S["methods"]}
    for m, k in (("pca_gmm", "Pca"), ("nichepca", "Nichepca"), ("linear_diffusion", "Lin")):
        OUT[f"ZDrop{k}"] = f"{drop[m]:.2f}"
    # largest change from z-scoring among the four learned methods (co-author wrote 0.013; GraphST is 0.0138)
    OUT["ZEffLearnedMax"] = f3(max(abs(drop[m]) for m in ("histar", "stagate", "graphst", "spaceflow")))
    d = S["ld_rank_per_dataset"]["dlpfc"]; oth = [d[c] for c in ("gmm_z", "kmeans50", "leiden", "mclust")]
    OUT["LdDlpfcOtherLo"], OUT["LdDlpfcOtherHi"] = str(min(oth)), str(max(oth))
    ORD = "zeroth first second third fourth fifth sixth seventh eighth ninth tenth eleventh twelfth thirteenth fourteenth fifteenth".split()
    OUT["LdDlpfcOtherLoOrd"], OUT["LdDlpfcOtherHiOrd"] = ORD[min(oth)], ORD[max(oth)]
    # (4) whole-brain, matched clustering: gap of CellCharter and STAGATE to linear diffusion; CellCharter own vs matched
    W = json.load(open(R("v9_added_matched.json")))["wholebrain"]["methods"]
    lin = W["linear_diffusion"]["matched"]["mean"]
    gaps = {m: W[m]["matched"]["mean"] - lin for m in ("cellcharter", "stagate")}
    OUT["WbMatGapMax"] = f3(max(gaps.values()))
    # CellCharter: own and matched means agree at three decimals; at full precision from the run records
    cc = wb_means()["cellcharter"]
    OUT["WbCcOwnFour"], OUT["WbCcMatFour"] = f"{cc['own']['mean']:.4f}", f"{cc['matched']['mean']:.4f}"
    OUT["WbCcRuns"], OUT["WbCcRunsDiffer"] = str(cc["n"]), str(int(cc["n_diff"]))
    assert cc["n"] == cc["n_diff"], "text says every CellCharter run differs between the two clusterings"
    # (5) depth: DLPFC gain on the real data (as fig_b2 reads it) and PCA's ARI at 300 counts on the thinned sections
    D = pd.DataFrame([json.loads(l) for l in open(R("v9_b2", "depth.jsonl"))])
    p300 = D[(D.method == "pca_gmm") & (D.target == 300)].groupby("section").ARI.mean()
    OUT["PcaThreeHLo"], OUT["PcaThreeHHi"] = f"{p300.min():.2f}", f"{p300.max():.2f}"
    ari = open(R("supp", "ari.tex")).read()
    row = lambda nm: [float(x) for x in [c.strip() for c in [l for l in ari.splitlines() if l.startswith(nm + " &")][0].replace("\\\\", "").split("&")][1:11]]
    OUT["DlpfcGain"] = s3(row("Linear diffusion")[1] - row("PCA")[1])
    B2 = json.load(open(R("v9_b2", "summary.json")))
    OUT["DepthGainThreeK"], OUT["DepthGainOneK"] = s3(B2["mean_gain_3000"]), s3(B2["mean_gain_1000"])
    # (6) smallest attainable Holm-adjusted P: number of exact tests times the smallest sign-flip P with seven groups (2/2^7)
    nE = len(json.load(open(R("v7_exact_tests.json")))["rows"])
    OUT["HolmFloor"] = f"{nE * 2 / 2 ** 7:.2f}"; OUT["NExact"] = str(nE)
    return bll


def s8_recount():
    """S8 on the 294 embeddings with more than 2000 observations (the set of the R mclust seed experiment, mcsNBig)."""
    L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
    lr = pd.DataFrame([dict(method=r["method"], dataset=r.get("dataset", "dlpfc"), slice=str(r["slice"]),
                            rng=max(f["ARI"] for f in r["fits"]) - min(f["ARI"] for f in r["fits"]), sd=np.std([f["ARI"] for f in r["fits"]]))
                       for r in L])
    ms = pd.read_csv(R("mclust_seed_summary.csv")); ms["slice"] = ms["slice"].astype(str)
    big = ms[ms.n > 2000]
    j = lr.merge(big[["dataset", "slice", "method", "rng"]].rename(columns={"rng": "mrng"}), on=["dataset", "slice", "method"])
    assert len(big) == 294 and len(j) == len(big), (len(big), len(j))
    OUT["StartsNBig"] = str(len(j)); OUT["StartsMeanBig"] = f"{j.rng.mean():.2f}"; OUT["StartsMedianBig"] = f"{j.rng.median():.2f}"
    OUT["StartsSdBig"] = f3(j.sd.mean()); OUT["McsMeanBigCheck"] = f"{j.mrng.mean():.2f}"
    OUT["StartsGtMclustBig"] = str(int((j.rng > j.mrng).sum()))
    OUT["StartsMeanAll"] = f"{lr.rng.mean():.2f}"; OUT["StartsNAll"] = str(len(lr))
    return j


def no_dev():
    """All 16 comparisons repeated without the six development sections (test sections only; stats_cluster_aware.py, key test_only)."""
    S = json.load(open(R("stats_cluster_aware.json")))["comparisons"]
    rows = []
    for k, v in S.items():
        proto, m = k.split("/")
        lo, hi = v["test_only"]["ci95"]
        cat = "above" if lo > 0 else "below" if hi < 0 else "unresolved"
        full = "above" if v["category"] == "baseline_better" else "below" if v["category"] == "baseline_worse" else "unresolved"
        if "bayes" in m:                               # as in the main text and make_supplement.verdict(): BayesSpace (Visium only) is unresolved
            full = cat = "unresolved"
        rows.append(dict(protocol=proto, method=v["method"], cat=cat, full=full, d=v["test_only"]["delta"]))
    T = pd.DataFrame(rows)
    for proto, k in (("robust", "Rob"), ("standard", "Std")):
        x = T[T.protocol == proto]
        OUT[f"NoDevAbove{k}"] = str(int((x.cat == "above").sum())); OUT[f"NoDevN{k}"] = str(len(x))
        OUT[f"NoDevSame{k}"] = str(int((x.cat == x.full).sum()))
        OUT[f"NoDevFullAbove{k}"] = str(int((x.full == "above").sum()))
        lost = x[(x.full == "above") & (x.cat != "above")].method.tolist()
        OUT[f"NoDevLost{k}"] = " and ".join(lost) if lost else "none"
        OUT[f"NoDevLostTo{k}"] = ", ".join(sorted(set(x[(x.full == "above") & (x.cat != "above")].cat))) or "none"
        OUT[f"NoDevGained{k}"] = str(int(((x.full != "above") & (x.cat == "above")).sum()))
    return T


def source_tables():
    """Supplementary source tables: added methods with matched and own clustering; whole-brain sections per section."""
    J = json.load(open(R("v9_added_matched.json"))); PRN = json.load(open(R("paper_review_numbers.json")))["A"]
    ds = ["dlpfc", "starmap", "merfish", "brca", "stereo"]; dsn = ["DLPFC", "STARmap", "MERFISH", "Breast", "Stereo-seq"]
    verdict = lambda v: {"baseline_better": "interval above zero", "baseline_worse": "interval below zero"}.get(v, v.replace("_", " "))
    lines = ["\\scriptsize", "\\begin{tabular}{llrrrrrrrl}", "\\toprule",
             "Method & Clustering & " + " & ".join(dsn) + " & $\\Delta$ & 95\\% interval & Verdict \\\\", "\\midrule"]
    for m in J["methods"]:
        for proto, nm in (("matched", "matched"), ("own", "own")):
            v = J["methods"][m][proto]
            # own rows: the difference, interval and verdict of Supplementary Table STextra and the main text (reference: linear diffusion
            # in the standardised runner), not the matched reference that v9_added_matched.py also applies to them
            e = PRN[m]["delta"] if proto == "own" else None              # full precision (results/paper_review_numbers.json, block A)
            e = dict(delta=e["d"], ci95=[e["lo"], e["hi"]], verdict=e["verdict"]) if e else None
            d, ci, vd = (e["delta"], e["ci95"], {"better": "interval above zero", "worse": "interval below zero"}.get(e["verdict"], e["verdict"])) \
                if e else (v["delta"], v["ci95"], verdict(v["category"]))
            lines.append(f"{LAB[m] if proto == 'matched' else ''} & {nm} & " + " & ".join(f"{v['means'][d_]:.3f}" for d_ in ds)
                         + f" & {s3(d)} & ({s3(ci[0])}, {s3(ci[1])}) & {vd} \\\\")
        lines.append("\\addlinespace")
    lines[-1] = "\\bottomrule\\end{tabular}"
    open(R("supp", "v10_src_added.tex"), "w").write("\n".join(lines) + "\n")
    W = wb_means(); secs = ["ABCA1-066", "ABCA1-085", "ABCA1-103"]
    order = sorted(W, key=lambda m: -W[m]["own"]["mean"])
    lines = ["\\scriptsize", "\\begin{tabular}{lrrrrrrrrrr}", "\\toprule",
             " & \\multicolumn{5}{c}{Own clustering} & \\multicolumn{5}{c}{Matched clustering} \\\\",
             "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}",
             "Method & " + " & ".join(secs) + " & Mean & Median & " + " & ".join(secs) + " & Mean & Median \\\\", "\\midrule"]
    for m in order:
        cells = []
        for proto in ("own", "matched"):
            v = W[m].get(proto)
            if not v:
                cells += ["n.a."] * 5; continue
            cells += [f"{v['sections'][s]:.4f}" if s in v["sections"] else "--" for s in secs] + [f"{v['mean']:.4f}", f"{v['median']:.4f}"]
        lines.append(f"{LAB.get(m, m)} & " + " & ".join(cells) + " \\\\")
    lines += ["\\bottomrule\\end{tabular}"]
    # the three-decimal values printed in the main text must match this table
    mac = "".join(open(f).read() for f in (R("paper_macros_v9.tex"), R("paper_macros_review.tex")) if os.path.exists(f))
    for k, m, proto in (("vwWbMatLin", "linear_diffusion", "matched"), ("vwWbMatCellcharter", "cellcharter", "matched"),
                        ("vwWbMatStagate", "stagate", "matched"), ("vwWbMatSpaceflow", "spaceflow", "matched"),
                        ("vwWbMatNichepca", "nichepca", "matched"), ("vwWbMatMender", "mender", "matched"),
                        ("rvAllenCellcharter", "cellcharter", "own"), ("rvAllenLin", "linear_diffusion", "own")):
        g = re.search(r"\\newcommand\{\\" + k + r"\}\{([^}]*)\}", mac)
        if g:
            assert g.group(1) == f"{W[m][proto]['mean']:.3f}", (k, g.group(1), W[m][proto]["mean"])
    open(R("supp", "v10_src_wholebrain.tex"), "w").write("\n".join(lines) + "\n")


def b1_unscaled():
    """Part 2: filled in when scripts/v10_run_all.sh has finished (V10_ALL_DONE in results/v10_run_all.log)."""
    if "V10_ALL_DONE" not in open(R("v10_run_all.log")).read():
        if os.environ.get("V10_PARTIAL") != "1":
            print("V10 run not finished: unscaled arm skipped"); return
        print("WARNING: V10 run not finished; macros from partial data (layout test only, never for release)")
    import v10_unscaled
    OUT.update(v10_unscaled.run())


if __name__ == "__main__":
    coauthor_checks(); j = s8_recount(); T = no_dev(); source_tables(); b1_unscaled()
    json.dump(OUT, open(R("v10_numbers.json"), "w"), indent=1)
    fix = lambda v: "$-$" + v[1:] if isinstance(v, str) and v.startswith("-") else v
    open(R("paper_macros_v10.tex"), "w").write("% Manuscript V10 numbers (scripts/v10_analysis.py; prefix vu)\n"
                                              + "".join(f"\\newcommand{{\\vu{k}}}{{{fix(v)}}}\n" for k, v in sorted(OUT.items())))
    for k, v in sorted(OUT.items()):
        print(f"vu{k} = {v}")
