"""V10 (docs/plans/plan_v10_unscaled_recluster.md): re-cluster the UNSCALED seed-0 embeddings (stored embedding as float64: no centring,
no scaling, no PCA) with k-means (50 starts), Leiden to K and R mclust EEE, with the settings of V9 Run 1 (scripts/v9_b1_recluster.py,
scripts/v9_b1_extra.py; functions imported unchanged). SEDR is added from scripts/v10_sedr_embed.py, in both the unscaled arm and the V9
z-scored arm (gmm_z, kmeans50, leiden, R mclust on 20 z-scored PCs).

  python scripts/v10_recluster.py --prep       # raw CSVs of the 312 V9 embeddings + whole-brain (for scripts/v10_mclust.R)
  python scripts/v10_recluster.py --prep-sedr  # after v10_sedr_embed.py: SEDR raw and z-scored CSVs; marks the CSV folders READY
  python scripts/v10_recluster.py --cluster    # k-means 50 and Leiden (unscaled, all); SEDR also gmm_raw, gmm_z, kmeans50_z, leiden_z
  python scripts/v10_recluster.py --collect    # R mclust labels -> results/v10_recluster/mclust_*.jsonl
Outputs in results/v10_recluster/."""
import argparse, csv, glob, json, os, sys, time, warnings
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from v9_b1_recluster import truth, zpcs, scores, leiden_k  # noqa: E402  (same functions as V9)
warnings.filterwarnings("ignore")
V9 = os.path.join(ROOT, "results", "v9_b1"); OUT = os.path.join(ROOT, "results", "v10_recluster")
SEDR = os.path.join(ROOT, "results", "v10_sedr_runs")
# CSV folder -> (R output folder, initialisation): read by scripts/v10_mclust.R
ARMS = {"csv_raw": ("mclust_raw", "full"), "csv_z_sedr": ("mclust_z_sedr", "full"), "csv_wb_raw": ("mclust_wb_raw", "default")}


def done_ids(f):
    return {json.loads(l)["id"] for l in open(f)} if os.path.exists(f) else set()


def write(f, rec):
    with open(f, "a") as fh:
        fh.write(json.dumps(rec) + "\n")


def raw(E):
    return np.asarray(E, np.float64)


def sedr_rows():
    rows = []
    for f in sorted(glob.glob(os.path.join(SEDR, "*__sedr__s0.json"))):
        r = json.load(open(f))
        if r.get("status") == "ok":
            rows.append(dict(dataset=r["dataset"], section=r["section"], method="sedr", n=r["n_obs"], dim_in=r["dim"], K=r["K"],
                             file=os.path.relpath(f[:-5] + ".npz", ROOT)))
    return rows


def save_csv(folder, ds, sec, m, K, Z):
    os.makedirs(os.path.join(OUT, folder), exist_ok=True)
    np.savetxt(os.path.join(OUT, folder, f"{ds}__{sec}__{m}__k{K}.csv"), Z, delimiter=",", fmt="%.7g")


def prep():
    rows = json.load(open(os.path.join(V9, "embeddings.json")))
    for r in rows:
        save_csv("csv_raw", r["dataset"], r["section"], r["method"], r["K"], raw(np.load(os.path.join(ROOT, r["file"]))["emb"]))
    wb = json.load(open(os.path.join(V9, "embeddings_wb.json")))
    for r in wb:
        save_csv("csv_wb_raw", r["dataset"], r["section"], r["method"], r["K"], raw(np.load(os.path.join(ROOT, r["file"]))["emb"]))
    open(os.path.join(OUT, "csv_wb_raw", "READY"), "w").write("ok\n")
    print(f"raw CSVs: {len(rows)} embeddings, {len(wb)} whole-brain", flush=True)


def prep_sedr():
    rows = sedr_rows()
    for r in rows:
        E = np.load(os.path.join(ROOT, r["file"]))["emb"]
        save_csv("csv_raw", r["dataset"], r["section"], "sedr", r["K"], raw(E))
        save_csv("csv_z_sedr", r["dataset"], r["section"], "sedr", r["K"], zpcs(E))
    all_rows = json.load(open(os.path.join(V9, "embeddings.json"))) + rows
    json.dump(all_rows, open(os.path.join(OUT, "embeddings.json"), "w"), indent=0)
    for d in ("csv_raw", "csv_z_sedr"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True); open(os.path.join(OUT, d, "READY"), "w").write("ok\n")
    print(f"SEDR CSVs: {len(rows)}; embeddings in total: {len(all_rows)}", flush=True)


def cluster():
    from sklearn.cluster import KMeans
    from anisost import robust_gmm
    out = os.path.join(OUT, "python_clusterers.jsonl"); done = done_ids(out)
    rows = sorted(json.load(open(os.path.join(OUT, "embeddings.json"))), key=lambda r: r["n"])
    wb = [dict(r, wholebrain=True) for r in json.load(open(os.path.join(V9, "embeddings_wb.json")))]
    for r in rows + wb:
        ds, sec, m, K = r["dataset"], r["section"], r["method"], r["K"]; y, v, _ = truth(ds, sec)
        z = np.load(os.path.join(ROOT, r["file"])); X = raw(z["emb"])
        todo = {"kmeans50_raw": lambda: (KMeans(K, n_init=50, random_state=0).fit_predict(X), None, None),
                "leiden_raw": lambda: leiden_k(X, K)}
        if m == "sedr":                                # SEDR is new in V10: the benchmark clustering and the V9 z-scored arm as well
            Z = zpcs(z["emb"])
            todo.update({"gmm_raw": lambda: (np.asarray(z["labels_matched"]), None, None),
                         "gmm_z": lambda: (robust_gmm(Z, K, seed=0), None, None),
                         "kmeans50": lambda: (KMeans(K, n_init=50, random_state=0).fit_predict(Z), None, None),
                         "leiden": lambda: leiden_k(Z, K)})
        for cl, fn in todo.items():
            jid = f"{ds}__{sec}__{m}__{cl}"
            if jid in done:
                continue
            t0 = time.time(); lab, kf, res = fn(); lab = np.asarray(lab); ari, nmi = scores(lab, y, v)
            write(out, dict(id=jid, dataset=ds, section=sec, method=m, clusterer=cl, K=K, wholebrain=bool(r.get("wholebrain")),
                            k_found=int(kf if kf is not None else len(np.unique(lab))), resolution=res, ARI=ari, NMI=nmi,
                            seconds=round(time.time() - t0, 2)))
        print("done", ds, sec, m, flush=True)
    print("PYTHON_DONE", flush=True)


def collect():
    n = {}
    for folder, (mdir, _) in ARMS.items():
        st = {}
        for sf in sorted(glob.glob(os.path.join(OUT, mdir, "status_*.csv"))):     # one status file per R worker
            for s in csv.DictReader(open(sf)):
                st[(s["dataset"], s["section"], s["method"])] = s
        cl = {"csv_raw": "mclust_raw", "csv_z_sedr": "mclust", "csv_wb_raw": "mclust_raw"}[folder]
        out = os.path.join(OUT, mdir + ".jsonl"); n_ok = n_all = 0
        with open(out, "w") as fh:
            for f in sorted(glob.glob(os.path.join(OUT, folder, "*__k*.csv"))):
                ds, sec, m, k = os.path.basename(f)[:-4].split("__"); K = int(k[1:]); n_all += 1
                rec = dict(id=f"{ds}__{sec}__{m}__{cl}", dataset=ds, section=sec, method=m, clusterer=cl, K=K, wholebrain=folder == "csv_wb_raw")
                lf = os.path.join(OUT, mdir, f"{ds}__{sec}__{m}.txt")
                if os.path.exists(lf) and os.path.getsize(lf) > 0:
                    y, v, _ = truth(ds, sec); lab = np.loadtxt(lf, dtype=int); ari, nmi = scores(lab, y, v)
                    rec.update(ARI=ari, NMI=nmi, k_found=int(len(np.unique(lab))), status="ok",
                               seconds=float(st.get((ds, sec, m), {}).get("seconds", "nan"))); n_ok += 1
                else:
                    s = st.get((ds, sec, m), {})
                    rec.update(status=s.get("status", "missing"), error=s.get("error", ""))
                fh.write(json.dumps(rec) + "\n")
        n[mdir] = (n_ok, n_all)
    print("mclust ok / all:", n)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); g = ap.add_mutually_exclusive_group(required=True)
    for a in ("prep", "prep-sedr", "cluster", "collect"):
        g.add_argument("--" + a, action="store_true")
    a = ap.parse_args()
    {"prep": prep, "prep_sedr": prep_sedr, "cluster": cluster, "collect": collect}[next(k for k, v in vars(a).items() if v)]()
