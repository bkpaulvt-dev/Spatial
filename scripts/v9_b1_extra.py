"""B1, amendment 1 (docs/plans/plan_v9_recluster_starts_depth.md): k-means with 50 starts on every embedding, and the reclustering of the
seed-0 whole-brain MERFISH embeddings (results/newdata_runs/allenmerfish__<section>__<method>__s0.npz).
  python scripts/v9_b1_extra.py --kmeans50     -> results/v9_b1/kmeans50.jsonl (resumable)
  python scripts/v9_b1_extra.py --wb-prep      -> results/v9_b1/embeddings_wb.json, z-scored PCs as CSV in results/v9_b1/csv_wb
  python scripts/v9_b1_extra.py --wb-cluster   -> results/v9_b1/wb_python.jsonl (gmm_raw, gmm_z, kmeans50, leiden; resumable)
  python scripts/v9_b1_extra.py --wb-collect   -> results/v9_b1/wb_mclust.jsonl (R mclust, default initialisation, set.seed(1))"""
import argparse, glob, json, os, sys, time, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from v9_b1_recluster import METHODS, OUT, truth, zpcs, scores, leiden_k  # noqa: E402
warnings.filterwarnings("ignore")
CSVWB = os.path.join(OUT, "csv_wb"); MCLWB = os.path.join(OUT, "mclust_wb")


def done_ids(f):
    return {json.loads(l)["id"] for l in open(f)} if os.path.exists(f) else set()


def write(f, rec):
    with open(f, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def kmeans50():
    from sklearn.cluster import KMeans
    out = os.path.join(OUT, "kmeans50.jsonl"); done = done_ids(out)
    for r in sorted(json.load(open(os.path.join(OUT, "embeddings.json"))), key=lambda r: r["n"]):
        jid = f"{r['dataset']}__{r['section']}__{r['method']}__kmeans50"
        if jid in done:
            continue
        y, v, K = truth(r["dataset"], r["section"]); Z = zpcs(np.load(os.path.join(ROOT, r["file"]))["emb"]); t0 = time.time()
        lab = KMeans(K, n_init=50, random_state=0).fit_predict(Z); ari, nmi = scores(lab, y, v)
        write(out, dict(id=jid, dataset=r["dataset"], section=r["section"], method=r["method"], clusterer="kmeans50", K=K, k_found=int(len(np.unique(lab))),
                        ARI=ari, NMI=nmi, seconds=round(time.time() - t0, 2)))
    print("kmeans50 done", flush=True)


def wb_prep():
    os.makedirs(CSVWB, exist_ok=True); rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "newdata_runs", "allenmerfish__*__s0.npz"))):
        ds, sec, m, _ = os.path.basename(f)[:-4].split("__"); z = np.load(f)
        if m not in METHODS or "emb" not in z.files:
            continue
        y, v, K = truth(ds, sec); Z = zpcs(z["emb"])
        np.savetxt(os.path.join(CSVWB, f"{ds}__{sec}__{m}__k{K}.csv"), Z, delimiter=",", fmt="%.6g")
        rows.append(dict(dataset=ds, section=sec, method=m, n=int(Z.shape[0]), K=K, file=os.path.relpath(f, ROOT)))
    json.dump(rows, open(os.path.join(OUT, "embeddings_wb.json"), "w"), indent=0)
    open(os.path.join(CSVWB, "READY"), "w").write("ok\n"); print("whole-brain embeddings:", len(rows), flush=True)


def wb_cluster():
    from sklearn.cluster import KMeans
    from anisost import robust_gmm
    out = os.path.join(OUT, "wb_python.jsonl"); done = done_ids(out)
    for r in json.load(open(os.path.join(OUT, "embeddings_wb.json"))):
        ds, sec, m, K = r["dataset"], r["section"], r["method"], r["K"]; y, v, _ = truth(ds, sec)
        z = np.load(os.path.join(ROOT, r["file"])); Z = zpcs(z["emb"])
        todo = {"gmm_raw": lambda: (np.asarray(z["labels_matched"]), None, None), "gmm_z": lambda: (robust_gmm(Z, K, seed=0), None, None),
                "kmeans50": lambda: (KMeans(K, n_init=50, random_state=0).fit_predict(Z), None, None), "leiden": lambda: leiden_k(Z, K)}
        for cl, fn in todo.items():
            jid = f"{ds}__{sec}__{m}__{cl}"
            if jid in done:
                continue
            t0 = time.time(); lab, kf, res = fn(); lab = np.asarray(lab); ari, nmi = scores(lab, y, v)
            write(out, dict(id=jid, dataset=ds, section=sec, method=m, clusterer=cl, K=K, k_found=int(kf if kf is not None else len(np.unique(lab))),
                            resolution=res, ARI=ari, NMI=nmi, seconds=round(time.time() - t0, 2)))
        print("wb done", sec, m, flush=True)


def wb_collect():
    import csv
    st = {}
    if os.path.exists(os.path.join(MCLWB, "status.csv")):
        for s in csv.DictReader(open(os.path.join(MCLWB, "status.csv"))):
            st[(s["dataset"], s["section"], s["method"])] = s
    n_ok = 0
    with open(os.path.join(OUT, "wb_mclust.jsonl"), "w") as fh:
        for r in json.load(open(os.path.join(OUT, "embeddings_wb.json"))):
            ds, sec, m = r["dataset"], r["section"], r["method"]; f = os.path.join(MCLWB, f"{ds}__{sec}__{m}.txt")
            rec = dict(id=f"{ds}__{sec}__{m}__mclust", dataset=ds, section=sec, method=m, clusterer="mclust", K=r["K"])
            if os.path.exists(f) and os.path.getsize(f) > 0:
                y, v, _ = truth(ds, sec); lab = np.loadtxt(f, dtype=int); ari, nmi = scores(lab, y, v)
                rec.update(ARI=ari, NMI=nmi, k_found=int(len(np.unique(lab))), status="ok"); n_ok += 1
            else:
                rec.update(status=st.get((ds, sec, m), {}).get("status", "missing"))
            fh.write(json.dumps(rec) + "\n")
    print("wb mclust ok:", n_ok)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); g = ap.add_mutually_exclusive_group(required=True)
    for a in ("kmeans50", "wb-prep", "wb-cluster", "wb-collect"):
        g.add_argument("--" + a, action="store_true")
    a = ap.parse_args()
    {"kmeans50": kmeans50, "wb_prep": wb_prep, "wb_cluster": wb_cluster, "wb_collect": wb_collect}[next(k for k, v in vars(a).items() if v)]()
