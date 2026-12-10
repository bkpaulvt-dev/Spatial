"""Manuscript V9, Figure 4D: linear diffusion minus each of the five added methods (CellCharter, MENDER, SpatialPCA, PRECAST, DR-SC)
under MATCHED clustering (every embedding clustered with the same 20-start best-likelihood Gaussian mixture, scripts/bench_run.py
robust_gmm -> "metrics_matched"), on the 24 sections of the accuracy analysis. Also the own-clustering difference for comparison
with Supplementary Table "extra" (results/supp/v2_extra.tex, scripts/paper_review_numbers.py), and the whole-brain MERFISH per-section
ARI under both protocols (Figure 4E). Reads existing records only; nothing is rerun.

Reference series: linear diffusion exactly as in scripts/stats_cluster_aware.py, protocol "robust" (key "linear_diffusion": the
pipeline records for DLPFC / STARmap / MERFISH and the runner's metrics_matched for breast cancer and Stereo-seq), so the 4D deltas are
on the same reference as Figure 4B. Sensitivity: the runner-only reference (benchmark_runs.jsonl linear_diffusion metrics_matched).
Bootstrap: hierarchical over the 7 groups (3 DLPFC donors, STARmap, MERFISH, breast cancer, Stereo-seq), 5000 resamples,
numpy default_rng(0), equal-weight mean of group means; classify() as stats_cluster_aware.py (margin 0.03).
Added methods: newest record per run id in review_runs_deepmed2.jsonl (r5__ tuning runs excluded) and review_runs_d3d4_deepmed2.jsonl,
mean over seeds per section.
Writes results/v9_added_matched.json and results/v9_added_matched.npz (draws d__matched__<m>, d__own__<m>).
python scripts/v9_added_matched.py"""
import json, os
import numpy as np, pandas as pd, yaml

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
R = lambda f: os.path.join(ROOT, "results", f)
B, MARGIN = 5000, 0.03
rng = np.random.default_rng(0)
ADDED = ["cellcharter", "mender", "spatialpca", "precast", "drsc"]

# ---- reference: linear diffusion, matched protocol, identical to scripts/stats_cluster_aware.py (STATS_SOURCE=pipeline)
rd = lambda f: pd.read_json(R(f), lines=True) if os.path.exists(R(f)) else pd.DataFrame()
a = rd("anisost_main.jsonl").assign(dataset="dlpfc"); b = rd("baselines.jsonl").assign(dataset="dlpfc")
e = rd("extra.jsonl"); g = rd("graphst.jsonl"); b3 = rd("baselines_3start.jsonl")
RUNNER_ONLY = ("brca", "stereo")


def newest(path, keep=lambda r: True):
    d = {}
    if os.path.exists(path):
        for l in open(path):
            try:
                r = json.loads(l)
            except Exception:
                continue
            if keep(r):
                d[r["id"]] = r
    return d


bench = newest(R("benchmark_runs.jsonl"))
ru = []
for r in bench.values():
    if r.get("status") != "ok" or r["dataset"] not in RUNNER_ONLY or r["method"] != "linear_diffusion": continue
    if isinstance(r.get("metrics_matched"), dict):
        ru.append(dict(dataset=r["dataset"], slice=str(r["section"]), seed=r["seed"], method="linear_diffusion", ARI=r["metrics_matched"]["ARI"]))
d = pd.concat([a, b, e, g, b3, pd.DataFrame(ru)], ignore_index=True)
d["slice"] = d["slice"].astype(str)
P = d.groupby(["dataset", "method", "slice"]).ARI.mean()
cfg = yaml.safe_load(open(os.path.join(ROOT, "configs", "datasets.yaml")))["datasets"]
SEC = pd.DataFrame([dict(dataset=ds, slice=str(s), cluster=(m.get("donor") if ds == "dlpfc" else ds), split=m["split"])
                    for ds, v in cfg.items() for s, m in v["sections"].items()])
REF = {(ds, s): float(P.loc[(ds, "linear_diffusion", s)]) for ds, s in zip(SEC.dataset, SEC.slice) if (ds, "linear_diffusion", s) in P.index}
assert len(REF) == len(SEC) == 24, (len(REF), len(SEC))
# cross-check against the published reference means (results/stats_cluster_aware.json, means_robust)
cs = json.load(open(R("stats_cluster_aware.json")))
for ds, v in cs["means_robust"]["linear_diffusion"].items():
    mine = np.mean([x for (d_, _), x in REF.items() if d_ == ds])
    assert abs(mine - v) < 1e-3, (ds, mine, v)
# sensitivity reference: the standardised runner for every dataset (own = matched for linear diffusion)
REF_RUNNER = {}
for r in bench.values():
    if r["method"] == "linear_diffusion" and r.get("status") == "ok" and isinstance(r.get("metrics_matched"), dict):
        REF_RUNNER.setdefault((r["dataset"], str(r["section"])), []).append(r["metrics_matched"]["ARI"])
REF_RUNNER = {k: float(np.mean(v)) for k, v in REF_RUNNER.items()}

review = newest(R("review_runs_deepmed2.jsonl"), lambda r: not r["method"].startswith("r5__"))
review.update(newest(R("review_runs_d3d4_deepmed2.jsonl")))


def per_section(recs, method, key):
    v = {}
    for r in recs.values():
        if r["method"] == method and r.get("status") == "ok" and isinstance(r.get(key), dict):
            v.setdefault((r["dataset"], str(r["section"])), []).append(r[key]["ARI"])
    return {k: (float(np.mean(x)), len(x)) for k, x in v.items()}


def hboot(delta, nboot=B):
    df = SEC.assign(v=[delta.get((ds, s), np.nan) for ds, s in zip(SEC.dataset, SEC.slice)]).dropna(subset=["v"])
    groups = [grp.v.values for _, grp in df.groupby("cluster")]
    point = float(np.mean([g_.mean() for g_ in groups]))
    draws = np.empty(nboot)
    for i in range(nboot):
        ci = rng.integers(0, len(groups), len(groups))
        draws[i] = np.mean([rng.choice(groups[c], len(groups[c])).mean() for c in ci])
    return draws, point, len(groups)


def classify(draws):
    lo95, hi95 = np.percentile(draws, [2.5, 97.5]); lo90, hi90 = np.percentile(draws, [5, 95])
    if -MARGIN <= lo90 and hi90 <= MARGIN: return "equivalent"
    if lo95 > 0: return "baseline_better"
    if hi95 < 0: return "baseline_worse"
    return "unresolved"


DS = ["dlpfc", "starmap", "merfish", "brca", "stereo"]
out = {"reference": "linear_diffusion (matched protocol of stats_cluster_aware.py)", "n_boot": B, "margin": MARGIN, "rng": "default_rng(0)",
       "order": "matched for the five methods in order, then own, then matched with the runner reference", "methods": {}}
draws_out = {}
for proto, key, ref in (("matched", "metrics_matched", REF), ("own", "metrics", REF), ("matched_runner_ref", "metrics_matched", REF_RUNNER)):
    for m in ADDED:
        ps = {k: v for k, v in per_section(review, m, key).items() if k[0] in DS}
        delta = {k: ref[k] - v[0] for k, v in ps.items() if k in ref}
        dr, pt, ng = hboot(delta)
        lo, hi = np.percentile(dr, [2.5, 97.5])
        means = {ds: round(float(np.mean([v[0] for k, v in ps.items() if k[0] == ds])), 4) for ds in DS if any(k[0] == ds for k in ps)}
        res = {"delta": round(pt, 4), "ci95": [round(float(lo), 4), round(float(hi), 4)],
               "ci90": [round(float(x), 4) for x in np.percentile(dr, [5, 95])], "median": round(float(np.median(dr)), 4),
               "category": classify(dr), "n_sections": len(delta), "groups": ng, "means": means,
               "per_dataset_delta": {ds: round(float(np.mean([v for k, v in delta.items() if k[0] == ds])), 4) for ds in DS if any(k[0] == ds for k in delta)},
               "seeds_per_section": sorted({v[1] for v in ps.values()}), "missing_sections": sorted(f"{k[0]}/{k[1]}" for k in ref if k not in ps)}
        out["methods"].setdefault(m, {})[proto] = res
        if proto != "matched_runner_ref":
            draws_out[f"d__{proto}__{m}"] = dr
# own-clustering values as published in Supplementary Table "extra" (results/paper_review_numbers.json, block A)
prn = json.load(open(R("paper_review_numbers.json")))
for m in ADDED:
    dd = prn["A"][m]["delta"]
    out["methods"][m]["own_supp_table_extra"] = {"delta": round(dd["d"], 4), "ci95": [round(dd["lo"], 4), round(dd["hi"], 4)],
                                                 "verdict": dd["verdict"], "n_sections": prn["A"][m]["n_sections"]}

# ---- whole-brain MERFISH (Allen ABC atlas, 3 held-out sections): per-section mean over seeds, own and matched
newdata = newest(R("newdata_runs_deepmed2.jsonl"))
allrecs = [r for r in list(newdata.values()) + list(review.values()) if r.get("dataset") == "allenmerfish"]
wb = {}
for r in allrecs:
    if r.get("status") != "ok": continue
    s = str(r["section"]); w = wb.setdefault(r["method"], {"own": {}, "matched": {}})
    w["own"].setdefault(s, []).append(r["metrics"]["ARI"])
    if isinstance(r.get("metrics_matched"), dict):
        w["matched"].setdefault(s, []).append(r["metrics_matched"]["ARI"])
WB = {}
for m, w in wb.items():
    WB[m] = {}
    for proto in ("own", "matched"):
        secs = {s: {"mean": round(float(np.mean(v)), 4), "n_seeds": len(v)} for s, v in sorted(w[proto].items())}
        if secs:
            WB[m][proto] = {"sections": secs, "mean": round(float(np.mean([x["mean"] for x in secs.values()])), 4),
                            "median": round(float(np.median([x["mean"] for x in secs.values()])), 4), "n_sections": len(secs)}
failed = sorted({r["method"] for r in allrecs} - set(WB))
out["wholebrain"] = {"methods": WB, "no_successful_run": failed,
                     "sources": ["results/newdata_runs_deepmed2.jsonl", "results/review_runs_deepmed2.jsonl", "results/review_runs_d3d4_deepmed2.jsonl"],
                     "note": "matched = runner metrics_matched (20-start GMM on the embedding); BASS has no embedding (own clustering only)"}
json.dump(out, open(R("v9_added_matched.json"), "w"), indent=1)
np.savez_compressed(R("v9_added_matched.npz"), **draws_out)

for m in ADDED:
    x = out["methods"][m]
    print(f"{m:12s} matched {x['matched']['delta']:+.3f} [{x['matched']['ci95'][0]:+.3f},{x['matched']['ci95'][1]:+.3f}] {x['matched']['category']:16s}"
          f" n={x['matched']['n_sections']} | own {x['own']['delta']:+.3f} [{x['own']['ci95'][0]:+.3f},{x['own']['ci95'][1]:+.3f}] {x['own']['category']:16s}"
          f" | table extra {x['own_supp_table_extra']['delta']:+.3f} [{x['own_supp_table_extra']['ci95'][0]:+.3f},{x['own_supp_table_extra']['ci95'][1]:+.3f}]"
          f" | runner-ref {x['matched_runner_ref']['delta']:+.3f} [{x['matched_runner_ref']['ci95'][0]:+.3f},{x['matched_runner_ref']['ci95'][1]:+.3f}]")
print("whole brain (mean over 3 sections; own | matched):")
for m in sorted(WB, key=lambda m: -WB[m]["own"]["median"]):
    o = WB[m]["own"]; mt = WB[m].get("matched")
    print(f"  {m:16s} own {o['mean']:.3f} (median {o['median']:.3f}, n={o['n_sections']}) {[v['mean'] for v in o['sections'].values()]}"
          + (f" | matched {mt['mean']:.3f} (median {mt['median']:.3f}) {[v['mean'] for v in mt['sections'].values()]}" if mt else " | matched n.a."))
print("no successful run:", failed)
