"""Spatial-MGCN per-epoch ARI trace (revision V5, plan item 4: "per-epoch results" for the checkpoint audit).

Runs the benchmark adapter scripts/new_methods.py::spatial_mgcn UNCHANGED (seed 0, same settings and data loader as the benchmark) and
records every call it makes to sklearn.metrics.adjusted_rand_score. The adapter clusters the embedding after each of its 201 epochs
with k-means (n_init 10, random_state = seed, so the clustering seed is shared by all epochs) and scores it against the annotation,
exactly what the released DLPFC_test.py does; the captured sequence is therefore the per-epoch ARI. Check: the last value must equal
the benchmark's final-epoch ARI and the maximum the stored label-selected ARI (results/benchmark_runs.jsonl, seed 0).

usage: python scripts/mgcn_epoch_trace.py <dataset> <section>   -> results/mgcn_epochs/<dataset>__<section>.json
"""
import json, os, sys, time, warnings
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
sys.path[:0] = [ROOT, HERE]
warnings.filterwarnings("ignore")


def main(ds, sec):
    import torch; torch.set_num_threads(1)
    import sklearn.metrics
    from spatialbench import metrics as M
    from spatialbench.data import load_section
    import new_methods
    trace = []
    orig = sklearn.metrics.adjusted_rand_score

    def rec(a, b):
        v = float(orig(a, b)); trace.append(v); return v
    sklearn.metrics.adjusted_rand_score = rec          # the adapter imports it from sklearn.metrics at call time
    a = load_section(ds, sec)
    truth = a.obs["ground_truth"].to_numpy(dtype=object); valid = M.valid_mask(truth)
    k = int(len(set(truth[valid].astype(str))))
    t0 = time.time()
    lab, _ = new_methods.spatial_mgcn(a, k, 0, ds)
    sklearn.metrics.adjusted_rand_score = orig
    final = float(orig(truth[valid].astype(str), np.asarray(lab)[valid]))
    out = {"dataset": ds, "section": sec, "seed": 0, "K": k, "n_epochs": len(trace), "epoch_ari": trace,
           "final_ari_recomputed": final, "label_selected": max(trace), "best_epoch": int(np.argmax(trace)),
           "wall_s": time.time() - t0, "host": os.uname().nodename}
    bench = None
    for l in open(os.path.join(ROOT, "results", "benchmark_runs.jsonl")):
        r = json.loads(l)
        if r["id"] == f"{ds}__{sec}__spatial_mgcn__s0" and r.get("status") == "ok":
            bench = r
    if bench:
        out["bench_final_ari"] = bench["metrics"]["ARI"]; out["bench_label_selected"] = bench["extra"].get("ARI_label_selected_epoch")
    os.makedirs(os.path.join(ROOT, "results", "mgcn_epochs"), exist_ok=True)
    json.dump(out, open(os.path.join(ROOT, "results", "mgcn_epochs", f"{ds}__{sec}.json"), "w"))
    print("DONE", ds, sec, len(trace), round(trace[-1], 4), out.get("bench_final_ari"), round(max(trace), 4), out.get("bench_label_selected"), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
