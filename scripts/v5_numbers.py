"""Revision V5 numbers -> results/paper_macros_v5.tex (prefix \\vf) and results/supp/v5_bayesspace_st.tex, v5_mgcn_epochs.tex,
docs/figures/nar_figS_mgcn_epochs.pdf. Missing inputs leave 'pending' macros so the manuscript builds at every stage.
 (1) BayesSpace with its square-lattice platform setting (platform 'ST') on the Stereo-seq sections (results/review_runs_deepmed2.jsonl,
     method bayesspace_st), compared with the benchmark methods on the sections it completed (primary protocol: matched clustering where
     the method outputs an embedding, its own clustering otherwise; seeds averaged within section).
 (2) Spatial-MGCN per-epoch ARI (results/mgcn_epochs/*.json from scripts/mgcn_epoch_trace.py).
 (3) Convergence of the Gaussian-mixture fits (results/v5_gmm_convergence.json from scripts/v5_gmm_convergence.py).
 (4) Clean-environment check V5 (results/clean_env_check_v5.txt)."""
import glob, json, os, re
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = lambda f: os.path.join(ROOT, "results", f)
M = {}; f3 = lambda x: f"{x:.3f}"; PEND = "\\todo{pending}"
NAMES = {"linear_diffusion": "Linear diffusion", "anisost": "AnisoST", "pca_gmm": "PCA", "histar": "HiSTaR", "graphst": "GraphST", "banksy_l0.2": "BANKSY ($\\lambda=0.2$)",
         "banksy_l0.8": "BANKSY ($\\lambda=0.8$)", "spagcn": "SpaGCN", "stagate": "STAGATE", "sedr": "SEDR", "spaceflow": "SpaceFlow", "nichepca": "NichePCA",
         "ccst": "CCST", "spatial_mgcn": "Spatial-MGCN", "deepst": "DeepST", "bass": "BASS", "bayesspace_st": "BayesSpace (platform ST)"}


def newest(files):
    d = {}
    for f in files:
        for l in open(f):
            r = json.loads(l); d[r["id"]] = r
    return d


# ---- (1) BayesSpace ST
rv = newest([R("review_runs_deepmed2.jsonl")])
st = {k: r for k, r in rv.items() if r.get("method") == "bayesspace_st"}
if st:
    ok = {k: r for k, r in st.items() if r["status"] == "ok"}
    secs_ok = sorted({r["section"] for r in ok.values()}); secs_all = sorted({r["section"] for r in st.values()})
    failed = sorted({r["section"] for r in st.values()} - set(secs_ok))
    bench = newest([R("benchmark_runs.jsonl"), R("benchmark_runs_bigmem.jsonl")])
    per = {}
    for r in bench.values():
        if r["dataset"] == "stereo" and r["status"] == "ok" and r["section"] in secs_ok:
            v = (r.get("metrics_matched") or {}).get("ARI", r["metrics"]["ARI"])
            per.setdefault(r["method"], {}).setdefault(r["section"], []).append(v)
    for r in ok.values():
        per.setdefault("bayesspace_st", {}).setdefault(r["section"], []).append(r["metrics"]["ARI"])
    means = {m: float(np.mean([np.mean(s[x]) for x in secs_ok])) for m, s in per.items() if all(x in s for x in secs_ok)}
    order = sorted(means, key=lambda m: -means[m]); rank = order.index("bayesspace_st") + 1
    M["vfBsStN"] = str(len(ok)); M["vfBsStJobs"] = str(len(st)); M["vfBsStSecOk"] = str(len(secs_ok)); M["vfBsStSecAll"] = str(len(secs_all))
    M["vfBsStFailSec"] = ", ".join(s.replace("_", " ") for s in failed) or "none"
    M["vfBsStMean"] = f3(means["bayesspace_st"]); M["vfBsStRank"] = str(rank); M["vfBsStNMeth"] = str(len(order))
    M["vfBsStBest"] = NAMES.get(order[0], order[0]); M["vfBsStBestV"] = f3(means[order[0]]); M["vfBsStLin"] = f3(means["linear_diffusion"])
    M["vfBsStSeedSD"] = f3(float(np.mean([np.std(per["bayesspace_st"][x], ddof=1) for x in secs_ok])))
    M["vfBsStPeak"] = f"{max(r['resources']['peak_rss_gb'] for r in ok.values()):.1f}"
    M["vfBsStFailPeak"] = f"{min(r['resources']['peak_rss_gb'] for k, r in st.items() if r['status'] != 'ok'):.0f}" if failed else "--"
    M["vfBsStHours"] = f"{np.median([r['resources']['wall_s'] for r in ok.values()]) / 3600:.1f}"
    with open(R("supp/v5_bayesspace_st.tex"), "w") as fh:
        fh.write("\\begin{tabular}{l" + "r" * (len(secs_ok) + 1) + "}\\toprule\nMethod & " + " & ".join(s.replace("_", " ") for s in secs_ok) + " & Mean \\\\\\midrule\n")
        for m in order:
            row = [np.mean(per[m][x]) for x in secs_ok]
            name = NAMES.get(m, m.replace("_", " "))
            fh.write(("\\textbf{" + name + "}" if m == "bayesspace_st" else name) + " & " + " & ".join(f"{v:.3f}" for v in row) + f" & {means[m]:.3f} \\\\\n")
        fh.write("\\bottomrule\\end{tabular}\n")
    print("BayesSpace ST", M["vfBsStMean"], "rank", rank, "of", len(order), "failed", failed)

# ---- (2) Spatial-MGCN per-epoch
E = [json.load(open(f)) for f in sorted(glob.glob(R("mgcn_epochs/*.json")))]
if E:
    match_f = sum(abs(e["epoch_ari"][-1] - e["bench_final_ari"]) < 1e-9 for e in E if "bench_final_ari" in e)
    match_l = sum(abs(e["label_selected"] - e["bench_label_selected"]) < 1e-9 for e in E if e.get("bench_label_selected") is not None)
    M["vfMgN"] = str(len(E)); M["vfMgNSel"] = str(sum(e["dataset"] != "brca" for e in E)); M["vfMgMatchFinal"] = str(match_f); M["vfMgMatchSel"] = str(match_l)
    M["vfMgNEpochs"] = str(E[0]["n_epochs"])
    groups = {}
    for e in E:
        groups.setdefault(e["dataset"], []).append(e)
    for ds, key in (("dlpfc", "Dlpfc"), ("starmap", "Starmap"), ("merfish", "Merfish"), ("brca", "Brca")):
        g = groups.get(ds, [])
        if not g:
            continue
        A = np.array([e["epoch_ari"] for e in g])
        M[f"vfMgBestEp{key}"] = f"{np.median([e['best_epoch'] for e in g]):g}"   # V9: was int(), which printed 29 for a median of 29.5
        M[f"vfMgBestEpMin{key}"] = str(int(min(e["best_epoch"] for e in g))); M[f"vfMgBestEpMax{key}"] = str(int(max(e["best_epoch"] for e in g)))
        M[f"vfMgSel{key}"] = f3(A.max(1).mean()); M[f"vfMgFinal{key}"] = f3(A[:, -1].mean())
        M[f"vfMgEpSD{key}"] = f3(float(np.mean(A[:, -50:].std(1))))   # epoch-to-epoch SD over the last 50 epochs (same clustering seed)
        M[f"vfMgN{key}"] = str(len(g))
    allA = np.array([e["epoch_ari"] for e in E])
    M["vfMgEpSD"] = f3(float(np.mean(allA[:, -50:].std(1))))
    M["vfMgLastFiftyRange"] = f3(float(np.mean(allA[:, -50:].max(1) - allA[:, -50:].min(1))))
    with open(R("supp/v5_mgcn_epochs.tex"), "w") as fh:
        fh.write("\\begin{tabular}{llrrrrrrr}\\toprule\nDataset & Section & Epoch 0 & Epoch 50 & Epoch 100 & Epoch 150 & Final (200) & Label-selected (epoch) & SD, last 50 \\\\\\midrule\n")
        for e in sorted(E, key=lambda e: (["dlpfc", "starmap", "merfish", "brca"].index(e["dataset"]), e["section"])):
            a = e["epoch_ari"]
            fh.write(f"{ {'dlpfc': 'DLPFC', 'starmap': 'STARmap', 'merfish': 'MERFISH', 'brca': 'Breast'}[e['dataset']]} & {e['section'].replace('_', ' ')} & "
                     + " & ".join(f"{a[i]:.3f}" for i in (0, 50, 100, 150, len(a) - 1)) + f" & {max(a):.3f} ({int(np.argmax(a))}) & {np.std(a[-50:]):.3f} \\\\\n")
        fh.write("\\bottomrule\\end{tabular}\n")
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 7, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    dsn = [d for d in ("dlpfc", "starmap", "merfish", "brca") if d in groups]
    fig, axs = plt.subplots(1, len(dsn), figsize=(18 / 2.54, 5.2 / 2.54), sharey=True, gridspec_kw={"wspace": 0.08, "left": 0.07, "right": 0.99, "bottom": 0.2, "top": 0.86})
    for ax, ds in zip(np.atleast_1d(axs), dsn):
        for e in groups[ds]:
            a = np.array(e["epoch_ari"]); ax.plot(a, color="#7a8794", lw=0.6, alpha=0.8)
            ax.plot(np.argmax(a), a.max(), "o", ms=2.6, color="#8E0152"); ax.plot(len(a) - 1, a[-1], "o", ms=2.6, mfc="white", mec="#222222", mew=0.6)
        ax.set_title({"dlpfc": "DLPFC", "starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast cancer"}[ds] + f" ({len(groups[ds])})", fontsize=7.5)
        ax.set_xlabel("Training epoch"); ax.set_xticks([0, 100, 200])
    np.atleast_1d(axs)[0].set_ylabel("ARI (k-means, shared seed)")
    fig.savefig(os.path.join(ROOT, "docs", "figures", "nar_figS_mgcn_epochs.pdf")); plt.close(fig)
    print("MGCN epochs", len(E), "final match", match_f, "selected match", match_l)

# ---- (3) GMM convergence
if os.path.exists(R("v5_gmm_convergence.json")):
    c = json.load(open(R("v5_gmm_convergence.json")))
    M["vfGmmNFits"] = f"{c['n_single_fits']:,}".replace(",", "{,}"); M["vfGmmConv"] = f"{c['single_converged']:,}".replace(",", "{,}")
    M["vfGmmNEmb"] = str(c["n_embeddings"]); M["vfGmmMatchedConv"] = str(c["matched_converged"])
    M["vfGmmMedIter"] = f"{c['single_median_iter']:.0f}"; M["vfGmmMaxIter"] = str(c["single_max_iter"])
    M["vfGmmPctConv"] = f"{100 * c['single_converged'] / c['n_single_fits']:.1f}"
    nc = c["not_converged_by_method"]
    M["vfGmmNotConv"] = ", ".join(f"{NAMES.get(k, k)} {v}" for k, v in sorted(nc.items(), key=lambda kv: -kv[1])) if nc else "none"

# ---- (4) clean-environment check
if os.path.exists(R("clean_env_check_v5.txt")):
    t = open(R("clean_env_check_v5.txt")).read()
    M["vfCleanFailed"] = str(t.count("FAILED:")); M["vfCleanRan"] = str(t.count("\nran: "))
    m = re.search(r"summary: (\d+) figure\(s\) regenerated pixel-identical.*?; (\d+) file\(s\) different", t)
    if m:
        M["vfCleanFigSame"] = m.group(1); M["vfCleanDiff"] = m.group(2)

with open(R("paper_macros_v5.tex"), "w") as fh:
    fh.write("% generated by scripts/v5_numbers.py\n")
    for k, v in sorted(M.items()):
        assert re.fullmatch(r"[A-Za-z]+", k), k
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(json.dumps(M, indent=0))
