"""B1 (docs/plans/plan_v9_recluster_starts_depth.md): recluster every saved seed-0 embedding with k-means, Leiden to K and R mclust
after z-scoring and 20 PCs, next to the benchmark's matched 20-start Gaussian mixture (raw embedding; labels_matched of the runner)
and the same mixture on the z-scored PCs.

  python scripts/v9_b1_recluster.py --prep      # list embeddings, write z-scored PCs as CSV for scripts/v9_b1_mclust.R
  python scripts/v9_b1_recluster.py --cluster   # k-means, Leiden, GMM (raw and z) -> results/v9_b1/python_clusterers.jsonl (resumable)
  python scripts/v9_b1_recluster.py --collect   # read the R mclust labels -> results/v9_b1/mclust.jsonl
Embeddings: results/b1_runs/<ds>__<sec>__<method>__s0.npz (regenerated) and results/cs_runs/...__s0.npz (crossed design)."""
import argparse, glob, json, os, sys, time, warnings
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
OUT = os.path.join(ROOT, "results", "v9_b1"); CSV = os.path.join(OUT, "csv"); MCL = os.path.join(OUT, "mclust")
METHODS = ["linear_diffusion", "anisost", "pca_gmm", "banksy_l0.2", "banksy_l0.8", "nichepca", "histar", "graphst", "stagate",
           "spaceflow", "sedr", "deepst", "ccst", "spatial_mgcn"]
warnings.filterwarnings("ignore")


def embeddings():
    out = {}
    for src in ("b1_runs", "cs_runs"):
        for f in sorted(glob.glob(os.path.join(ROOT, "results", src, "*__s0.npz"))):
            ds, sec, m, _ = os.path.basename(f)[:-4].split("__")
            if m in METHODS:
                out.setdefault((ds, sec, m), f)
    return out


_T = {}


def truth(ds, sec):
    if (ds, sec) not in _T:
        from spatialbench.data import load_section
        from spatialbench import metrics as M
        y = load_section(ds, sec).obs["ground_truth"].to_numpy(dtype=object); v = M.valid_mask(y)
        _T[(ds, sec)] = (y, v, len(set(y[v].astype(str))))
    return _T[(ds, sec)]


def zpcs(E):
    from sklearn.decomposition import PCA
    E = np.asarray(E, np.float64); sd = E.std(0); E = (E - E.mean(0)) / np.where(sd > 0, sd, 1)
    return PCA(n_components=min(20, E.shape[1]), random_state=0).fit_transform(E)


def scores(lab, y, v):
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
    return float(adjusted_rand_score(y[v].astype(str), lab[v])), float(normalized_mutual_info_score(y[v].astype(str), lab[v]))


def leiden_k(Z, K):
    import anndata as ad, scanpy as sc
    A = ad.AnnData(Z.astype(np.float32)); sc.pp.neighbors(A, n_neighbors=15, use_rep="X", random_state=0)

    def run(r):
        try:
            sc.tl.leiden(A, resolution=r, random_state=0, flavor="igraph", n_iterations=2, directed=False, key_added="l")
        except TypeError:
            sc.tl.leiden(A, resolution=r, random_state=0, key_added="l")
        return A.obs["l"].astype(int).to_numpy()
    lo, hi, best = 0.005, 5.0, None
    for _ in range(40):
        mid = float(np.sqrt(lo * hi)); lab = run(mid); k = len(np.unique(lab))
        if best is None or abs(k - K) < abs(best[1] - K):
            best = (lab, k, mid)
        if k == K:
            break
        lo, hi = (mid, hi) if k < K else (lo, mid)
    return best


def prep():
    os.makedirs(CSV, exist_ok=True); E = embeddings(); rows = []
    for (ds, sec, m), f in sorted(E.items()):
        y, v, K = truth(ds, sec); Z = zpcs(np.load(f)["emb"])
        np.savetxt(os.path.join(CSV, f"{ds}__{sec}__{m}__k{K}.csv"), Z, delimiter=",", fmt="%.6g")
        lf = os.path.join(CSV, f"{ds}__{sec}__labels.csv")
        if not os.path.exists(lf):
            open(lf, "w").write("\n".join(str(t) if ok else "NA" for t, ok in zip(y, v)) + "\n")
        rows.append(dict(dataset=ds, section=sec, method=m, n=int(Z.shape[0]), dim_in=int(np.load(f)["emb"].shape[1]), K=K, file=os.path.relpath(f, ROOT)))
    json.dump(rows, open(os.path.join(OUT, "embeddings.json"), "w"), indent=0)
    missing = [(ds, s, m) for ds, s in {(r["dataset"], r["section"]) for r in rows} for m in METHODS if not any(
        r["dataset"] == ds and r["section"] == s and r["method"] == m for r in rows)]
    print(f"embeddings: {len(rows)}; missing (dataset, section, method): {len(missing)}", sorted({m for _, _, m in missing}))


def cluster():
    from sklearn.cluster import KMeans
    from anisost import robust_gmm
    out = os.path.join(OUT, "python_clusterers.jsonl")
    done = {json.loads(l)["id"] for l in open(out)} if os.path.exists(out) else set()
    rows = sorted(json.load(open(os.path.join(OUT, "embeddings.json"))), key=lambda r: r["n"])
    for r in rows:
        ds, sec, m, K = r["dataset"], r["section"], r["method"], r["K"]; y, v, _ = truth(ds, sec)
        z = np.load(os.path.join(ROOT, r["file"])); Z = zpcs(z["emb"])
        todo = {"gmm_raw": lambda: (np.asarray(z["labels_matched"]), None, None),
                "gmm_z": lambda: (robust_gmm(Z, K, seed=0), None, None),
                "kmeans": lambda: (KMeans(K, n_init=20, random_state=0).fit_predict(Z), None, None),
                "leiden": lambda: leiden_k(Z, K)}
        for cl, fn in todo.items():
            jid = f"{ds}__{sec}__{m}__{cl}"
            if jid in done:
                continue
            t0 = time.time(); lab, kf, res = fn(); lab = np.asarray(lab)
            ari, nmi = scores(lab, y, v)
            rec = dict(id=jid, dataset=ds, section=sec, method=m, clusterer=cl, K=K, k_found=int(kf if kf is not None else len(np.unique(lab))),
                       resolution=res, ARI=ari, NMI=nmi, seconds=round(time.time() - t0, 2))
            with open(out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
        print("done", ds, sec, m, flush=True)


def collect():
    out = os.path.join(OUT, "mclust.jsonl"); rows = json.load(open(os.path.join(OUT, "embeddings.json"))); n_ok = 0
    st = {}
    if os.path.exists(os.path.join(MCL, "status.csv")):
        import csv
        for s in csv.DictReader(open(os.path.join(MCL, "status.csv"))):
            st[(s["dataset"], s["section"], s["method"])] = s
    with open(out, "w") as fh:
        for r in rows:
            ds, sec, m = r["dataset"], r["section"], r["method"]; f = os.path.join(MCL, f"{ds}__{sec}__{m}.txt")
            rec = dict(id=f"{ds}__{sec}__{m}__mclust", dataset=ds, section=sec, method=m, clusterer="mclust", K=r["K"])
            if os.path.exists(f) and os.path.getsize(f) > 0:
                y, v, _ = truth(ds, sec); lab = np.loadtxt(f, dtype=int); ari, nmi = scores(lab, y, v)
                rec.update(ARI=ari, NMI=nmi, k_found=int(len(np.unique(lab))), seconds=float(st.get((ds, sec, m), {}).get("seconds", "nan")),
                           status="ok"); n_ok += 1
            else:
                rec.update(status=st.get((ds, sec, m), {}).get("status", "missing"))
            fh.write(json.dumps(rec) + "\n")
    print(f"mclust ok: {n_ok} of {len(rows)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prep", action="store_true"); g.add_argument("--cluster", action="store_true"); g.add_argument("--collect", action="store_true")
    a = ap.parse_args()
    prep() if a.prep else cluster() if a.cluster else collect()
