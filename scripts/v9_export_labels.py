"""Manuscript V9 (co-author to-do, code release): per-run cluster labels, so that every map and score can be rebuilt without the
embeddings. Reads the run stores in results/ (labels only; embeddings are not exported) and writes
  results/release/run_labels.npz        one int16 array per run and protocol: "<store>/<run id>/default" (the method's own clustering)
                                         and ".../matched" (the same 20-start Gaussian mixture for every embedding); -1 = no label
  results/release/run_labels_index.csv  store, run id, dataset, section, method, seed, number of spots or cells, protocols present
The label order is the order of the spots or cells in the processed section files of the release (the order used by every score).
Spatial-MGCN stopping-rule runs (review_a9_labels) are exported as ".../default_epoch", ".../plateau" and ".../final_epoch".
    python scripts/v9_export_labels.py"""
import csv, glob, os, re
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); R = lambda *p: os.path.join(ROOT, "results", *p)
STORES = ["b1_runs", "cs_runs", "cavity_runs", "newdata_runs", "review_runs", "review_a9_labels", "v8_fig1_runs"]
os.makedirs(R("release"), exist_ok=True)
arrs, rows = {}, []
for st in STORES:
    for f in sorted(glob.glob(R(st, "*.npz"))):
        rid = os.path.basename(f)[:-4]
        z = np.load(f, allow_pickle=True)
        parts = rid.split("__")
        seed = re.search(r"__s(\d+)$", rid)
        out = {}
        if "labels" in z.files:
            out["default"] = z["labels"]
            if "labels_matched" in z.files:
                out["matched"] = z["labels_matched"]
        else:
            for k, nm in (("labels_F", "default_epoch"), ("labels_P", "plateau"), ("labels_L", "final_epoch")):
                if k in z.files:
                    out[nm] = z[k]
        for k, v in out.items():
            v = np.asarray(v)
            assert v.min() >= -1 and v.max() < 32767, (rid, k)
            arrs[f"{st}/{rid}/{k}"] = v.astype(np.int16)
        n = len(next(iter(out.values())))
        method = parts[2] if len(parts) > 3 and st != "review_a9_labels" else ("spatial_mgcn" if st == "review_a9_labels" else "")
        rows.append(dict(store=st, run=rid, dataset=parts[0], section=parts[1], method=method, seed=seed.group(1) if seed else "",
                         n=n, protocols=";".join(out)))
np.savez_compressed(R("release", "run_labels.npz"), **arrs)
with open(R("release", "run_labels_index.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"{len(rows)} runs, {len(arrs)} label arrays; {os.path.getsize(R('release', 'run_labels.npz')) / 1e6:.1f} MB")
