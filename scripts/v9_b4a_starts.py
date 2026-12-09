"""B4a (docs/plans/plan_v9_recluster_starts_depth.md): spread of the 20-start protocol itself. For each of the 63 seed-0 embeddings of
the crossed-seed design (results/cs_runs), 200 single-start tied Gaussian mixtures (settings of anisost.robust_gmm: reg_covar 1e-5;
random_state 0..199) on the raw embedding; ARI on annotated spots and mean log-likelihood of every fit.
Starts 0..19 are the single starts of scripts/cs_analysis.py (consistency check).
  python scripts/v9_b4a_starts.py   -> results/v9_b4a/starts.jsonl (one line per embedding; resumable)"""
import glob, json, os, sys, time, warnings
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from v9_b1_recluster import truth  # noqa: E402
warnings.filterwarnings("ignore")
N = 200
OUT = os.path.join(ROOT, "results", "v9_b4a"); os.makedirs(OUT, exist_ok=True); out = os.path.join(OUT, "starts.jsonl")


def main():
    from sklearn.mixture import GaussianMixture
    from sklearn.metrics import adjusted_rand_score
    done = {json.loads(l)["id"] for l in open(out)} if os.path.exists(out) else set()
    files = sorted(glob.glob(os.path.join(ROOT, "results", "cs_runs", "*__s0.npz")), key=lambda f: np.load(f)["emb"].shape[0])
    for f in files:
        ds, sec, m, _ = os.path.basename(f)[:-4].split("__"); jid = f"{ds}__{sec}__{m}"
        if jid in done:
            continue
        y, v, K = truth(ds, sec); Z = np.asarray(np.load(f)["emb"], np.float64); yt = y[v].astype(str)
        ari, ll, conv, t0 = [], [], [], time.time()
        for r in range(N):
            g = GaussianMixture(n_components=K, covariance_type="tied", n_init=1, reg_covar=1e-5, random_state=r).fit(Z)
            ari.append(float(adjusted_rand_score(yt, g.predict(Z)[v]))); ll.append(float(g.score(Z))); conv.append(bool(g.converged_))
        with open(out, "a") as fh:
            fh.write(json.dumps(dict(id=jid, dataset=ds, section=sec, method=m, K=K, n=int(Z.shape[0]), ari=ari, loglik=ll,
                                     n_converged=int(sum(conv)), seconds=round(time.time() - t0, 1))) + "\n")
        print("done", jid, round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main()
