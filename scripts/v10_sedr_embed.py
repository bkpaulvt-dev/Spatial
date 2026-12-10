"""V10 (docs/plans/plan_v10_unscaled_recluster.md): regenerate SEDR's seed-0 embeddings on the 24 sections for the re-clustering.

SEDR's regenerated runs (results/b1_runs) failed inside its own R mclust call (mclust 6.1.3: "length of 'dimnames' [2] not equal to
array extent"), after the embedding had been computed. This script runs the unchanged adapter scripts/new_methods.py:sedr with the same
steps as scripts/bench_run.py (load_section, K from the annotation, matched 20-start Gaussian mixture with the run seed). Only SEDR's own
mclust call is replaced by a stub, because its own clustering is not used in the re-clustering. No method code or setting is changed and
SEDR's benchmark results are not touched.

Reproduction check: the matched ARI on each regenerated embedding is compared with the stored benchmark value (results/benchmark_runs.jsonl).
    python scripts/v10_sedr_embed.py            -> results/v10_sedr_runs/<ds>__<sec>__sedr__s0.{npz,json} (resumable)
"""
import json, os, sys, time, traceback, warnings
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
OUT = os.path.join(ROOT, "results", "v10_sedr_runs")
warnings.filterwarnings("ignore")


def stored_matched():
    out = {}
    for l in open(os.path.join(ROOT, "results", "benchmark_runs.jsonl")):
        r = json.loads(l)
        if r.get("method") == "sedr" and r.get("seed") == 0 and r.get("status") == "ok":
            out[(r["dataset"], r["section"])] = r.get("metrics_matched", {}).get("ARI")
    return out


def main():
    import torch
    torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", 1)))
    import new_methods
    from anisost import robust_gmm
    from spatialbench import metrics as M
    from spatialbench.data import load_section
    from sklearn.metrics import adjusted_rand_score

    def own_clustering_not_run(Z, k, seed):          # replaces only SEDR's own R mclust call (see module docstring)
        return np.full(np.asarray(Z).shape[0], -1, dtype=int)
    new_methods.mclust_eee = own_clustering_not_run

    os.makedirs(OUT, exist_ok=True)
    ref = stored_matched()
    jobs = sorted(ref)
    print(f"SEDR sections with a stored seed-0 run: {len(jobs)}", flush=True)
    for ds, sec in jobs:
        jid = f"{ds}__{sec}__sedr__s0"
        if os.path.exists(os.path.join(OUT, jid + ".json")):
            continue
        rec = dict(id=jid, method="sedr", dataset=ds, section=sec, seed=0, own_clustering="not run (stub; see v10_sedr_embed.py)")
        try:
            a = load_section(ds, sec)
            truth = a.obs["ground_truth"].to_numpy(dtype=object); valid = M.valid_mask(truth)
            k = int(len(set(truth[valid].astype(str))))
            rec.update(K=k, n_obs=int(a.n_obs))
            t0 = time.time(); _, emb = new_methods.sedr(a, k, 0, ds); rec["method_s"] = round(time.time() - t0, 1)
            emb = np.asarray(emb, float)
            lab_m = robust_gmm(emb, k, seed=0)
            ari = float(adjusted_rand_score(truth[valid].astype(str), lab_m[valid]))
            rec.update(dim=int(emb.shape[1]), matched_ARI=ari, stored_matched_ARI=ref[(ds, sec)],
                       abs_diff=abs(ari - ref[(ds, sec)]) if ref[(ds, sec)] is not None else None, status="ok")
            np.savez_compressed(os.path.join(OUT, jid + ".npz"), labels_matched=lab_m, valid=valid, emb=emb.astype(np.float32))
        except Exception as e:  # noqa: BLE001
            rec.update(status="error", error=f"{type(e).__name__}: {e}"[:800], trace=traceback.format_exc()[-1200:])
        json.dump(rec, open(os.path.join(OUT, jid + ".json"), "w"))
        print(jid, rec["status"], rec.get("matched_ARI"), rec.get("stored_matched_ARI"), flush=True)
    print("SEDR_EMBED_DONE", flush=True)


if __name__ == "__main__":
    main()
