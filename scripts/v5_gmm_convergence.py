"""Revision V5 (plan item 2: document convergence of the Gaussian-mixture clustering). Refits the 20 single-start tied Gaussian
mixtures of scripts/cs_analysis.py (same call: covariance_type='tied', n_init=1, reg_covar=1e-5, random_state=0..19, scikit-learn
defaults tol=1e-3, max_iter=100, init_params='kmeans') on the seed-0 embeddings of the crossed-seed experiment (7 sections x 9 methods)
and records whether each fit converged and its number of EM iterations; also the 20-start fit used by matched clustering.
-> results/v5_gmm_convergence.csv and .json.   python scripts/v5_gmm_convergence.py [--workers 2]"""
import argparse, json, os, sys, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
warnings.filterwarnings("ignore")
from cs_analysis import SECTIONS, METHODS, RUNS  # noqa: E402


def fit(args):
    ds, sec, m = args
    from sklearn.mixture import GaussianMixture
    from spatialbench.data import load_section
    from spatialbench import metrics as M
    f = os.path.join(RUNS, f"{ds}__{sec}__{m}__s0.npz")
    if not os.path.exists(f):
        return []
    Z = np.asarray(np.load(f, allow_pickle=True)["emb"], np.float64)
    a = load_section(ds, sec); t = a.obs["ground_truth"].to_numpy(dtype=object); K = int(len(set(t[M.valid_mask(t)].astype(str))))
    rows = []
    for r in range(20):
        g = GaussianMixture(K, covariance_type="tied", n_init=1, reg_covar=1e-5, random_state=r).fit(Z)
        rows.append(dict(dataset=ds, section=sec, method=m, kind="single", start=r, converged=bool(g.converged_), n_iter=int(g.n_iter_), dim=int(Z.shape[1]),
                         scale_sd=float(Z.std(0).mean())))
    g = GaussianMixture(K, covariance_type="tied", n_init=20, reg_covar=1e-5, random_state=0).fit(Z)
    rows.append(dict(dataset=ds, section=sec, method=m, kind="matched20", start=-1, converged=bool(g.converged_), n_iter=int(g.n_iter_), dim=int(Z.shape[1]),
                     scale_sd=float(Z.std(0).mean())))
    return rows


if __name__ == "__main__":
    import pandas as pd
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2); a = ap.parse_args()
    jobs = [(ds, sec, m) for ds, sec, _ in SECTIONS for m in METHODS]
    with ProcessPoolExecutor(a.workers) as ex:
        rows = [r for rr in ex.map(fit, jobs) for r in rr]
    df = pd.DataFrame(rows); df.to_csv(os.path.join(ROOT, "results", "v5_gmm_convergence.csv"), index=False)
    s = df[df.kind == "single"]
    out = {"n_embeddings": int(df[df.kind == "matched20"].shape[0]), "n_single_fits": int(len(s)), "single_converged": int(s.converged.sum()),
           "single_median_iter": float(s.n_iter.median()), "single_max_iter": int(s.n_iter.max()),
           "matched_converged": int(df[df.kind == "matched20"].converged.sum()),
           "not_converged_by_method": s[~s.converged].groupby("method").size().to_dict(),
           "dim_by_method": s.groupby("method").dim.first().to_dict(), "scale_sd_range": [float(s.scale_sd.min()), float(s.scale_sd.max())]}
    json.dump(out, open(os.path.join(ROOT, "results", "v5_gmm_convergence.json"), "w"), indent=1); print(json.dumps(out, indent=1))
