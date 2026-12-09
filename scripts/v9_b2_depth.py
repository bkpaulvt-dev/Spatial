"""B2 (docs/plans/plan_v9_recluster_starts_depth.md): depth thinning. Breast cancer and the three Stereo-seq sections are thinned
binomially to 300, 1000 and 3000 counts per spot (each count kept with probability target/total; spots at or below the target
unchanged; thinning seeds 0, 1, 2) and run with the unchanged adapters of linear diffusion and PCA (seed 0; 20-start mixture).
  python scripts/v9_b2_depth.py   -> results/v9_b2/depth.jsonl (resumable)"""
import json, os, sys, time, warnings
import numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
warnings.filterwarnings("ignore")
SECTIONS = [("brca", "block_a_1"), ("stereo", "E9.5_E1S1"), ("stereo", "E10.5_E2S1"), ("stereo", "E10.5_E1S1")]
TARGETS = [None, 3000, 1000, 300]; SEEDS = [0, 1, 2]; METHODS = ["linear_diffusion", "pca_gmm"]
OUT = os.path.join(ROOT, "results", "v9_b2"); os.makedirs(OUT, exist_ok=True); out = os.path.join(OUT, "depth.jsonl")


def thin(X, target, seed):
    X = sp.csr_matrix(X, dtype=np.float64).copy(); tot = np.asarray(X.sum(1)).ravel()
    p = np.minimum(1.0, target / np.maximum(tot, 1)); rng = np.random.default_rng(seed)
    rowp = np.repeat(p, np.diff(X.indptr)); X.data = rng.binomial(np.rint(X.data).astype(np.int64), rowp).astype(np.float64)
    X.eliminate_zeros(); return X.astype(np.float32)


def main():
    from adapters import ADAPTERS
    from spatialbench.data import load_section
    from spatialbench import metrics as M
    from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score
    done = {json.loads(l)["id"] for l in open(out)} if os.path.exists(out) else set()
    for ds, sec in SECTIONS:
        a = load_section(ds, sec); y = a.obs["ground_truth"].to_numpy(dtype=object); v = M.valid_mask(y); K = len(set(y[v].astype(str)))
        for tgt in TARGETS:
            for s in ([0] if tgt is None else SEEDS):
                b = a.copy()
                if tgt is not None:
                    b.X = thin(a.X, tgt, s)
                med = float(np.median(np.asarray(sp.csr_matrix(b.X).sum(1)).ravel()))
                for m in METHODS:
                    jid = f"{ds}__{sec}__{'full' if tgt is None else tgt}__t{s}__{m}"
                    if jid in done:
                        continue
                    t0 = time.time(); lab = np.asarray(ADAPTERS[m](b, K, 0, ds)["labels"])
                    rec = dict(id=jid, dataset=ds, section=sec, target=tgt, thin_seed=s, method=m, K=K, median_counts=med,
                               ARI=float(adjusted_rand_score(y[v].astype(str), lab[v])), NMI=float(normalized_mutual_info_score(y[v].astype(str), lab[v])),
                               seconds=round(time.time() - t0, 1))
                    with open(out, "a") as fh:
                        fh.write(json.dumps(rec) + "\n")
                    print(jid, round(rec["ARI"], 3), flush=True)


if __name__ == "__main__":
    main()
