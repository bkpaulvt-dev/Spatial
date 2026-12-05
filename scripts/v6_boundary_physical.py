"""Revision V6 (plan item 3b: "use a physical width or area measure where coordinate units are comparable"). Physical-unit version of
scripts/v3_boundary_size.py (same runs: linear diffusion and PCA, benchmark settings, matched clustering, seeds 0-2; same per-spot
correctness under the one-to-one Hungarian matching of clusters to annotated domains).

Coordinate units (configs/datasets.yaml): Visium (DLPFC, breast cancer) full-resolution pixels with a documented 100 um centre-to-centre
spacing, so um = 100 / median nearest-neighbour distance; Stereo-seq bin50 grid with a documented ~25 um bin, so um = 25 / median spacing;
MERFISH coordinates in micrometres (cell centroids of Moffitt et al. 2018, as distributed); STARmap coordinates have no documented unit, so
STARmap is excluded from the physical analysis (it stays in the spacing-based Table S31).
Measures, with bins fixed before this analysis was run:
  * distance of a spot to the nearest spot of another annotated domain, um: <=100, 100-250, 250-500, >500;
  * area of the spot's annotated domain, mm^2 = number of spots of the domain x area per spot, where area per spot = convex-hull area of
    the annotated spots / number of annotated spots: <0.1, 0.1-0.5, 0.5-2, >2.
Effect = accuracy(linear diffusion) - accuracy(PCA) per bin, averaged over seeds, then sections, then groups (DLPFC donors, MERFISH,
breast cancer, Stereo-seq), as in Table S31.  -> results/v6_boundary_physical.csv / .json, results/supp/v6_bound_physical.tex
python scripts/v6_boundary_physical.py [--workers 2]"""
import argparse, json, os, sys, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, yaml

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
warnings.filterwarnings("ignore")
UM_PER_SPACING = {"dlpfc": 100.0, "brca": 100.0, "stereo": 25.0}   # documented spacings; merfish: coordinates already in um
DBINS = [(0, 100.5, "<=100"), (100.5, 250, "100-250"), (250, 500, "250-500"), (500, 1e12, ">500")]
ABINS = [(0, 0.1, "<0.1"), (0.1, 0.5, "0.1-0.5"), (0.5, 2.0, "0.5-2"), (2.0, 1e12, ">2")]
GORD = ["Br5292", "Br5595", "Br8100", "merfish", "brca", "stereo"]
GN = {"merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo-seq"}


def job(args):
    ds, sec, seed = args
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial import cKDTree, ConvexHull
    from adapters import ADAPTERS
    from spatialbench.data import load_section
    from spatialbench import metrics as M
    a = load_section(ds, sec); truth = a.obs["ground_truth"].to_numpy(dtype=object); v = M.valid_mask(truth)
    C = np.asarray(a.obsm["spatial"], float); k = int(len(set(truth[v].astype(str))))
    sp = float(np.median(cKDTree(C).query(C, k=2)[0][:, 1]))
    scale = UM_PER_SPACING[ds] / sp if ds in UM_PER_SPACING else 1.0          # um per coordinate unit
    t = truth[v].astype(str); Cv = C[v] * scale; dist = np.empty(len(t))
    for lab in np.unique(t):
        o = t != lab
        dist[t == lab] = cKDTree(Cv[o]).query(Cv[t == lab])[0] if o.any() else np.inf
    a_spot = ConvexHull(Cv).volume / 1e6 / len(t)                                # mm^2 per annotated spot
    area = pd.Series(t).map(pd.Series(t).value_counts()).to_numpy() * a_spot
    rows = []
    for m in ("linear_diffusion", "pca_gmm"):
        lab = np.asarray(ADAPTERS[m](a, k, seed, ds)["labels"])[v]
        doms, ti = np.unique(t, return_inverse=True); cl, li = np.unique(lab, return_inverse=True)
        cont = np.zeros((len(cl), len(doms))); np.add.at(cont, (li, ti), 1)
        r, c = linear_sum_assignment(-cont); mp = dict(zip(r, c))
        ok = np.array([mp.get(x, -1) == y for x, y in zip(li, ti)])
        base = dict(dataset=ds, section=sec, seed=seed, method=m, um_per_unit=scale, spacing_um=sp * scale, mm2_per_spot=a_spot,
                    section_mm2=a_spot * len(t), knn6_um=float(np.median(cKDTree(Cv).query(Cv, k=7)[0][:, 6])))
        for kind, val, bins in (("distance_um", dist, DBINS), ("area_mm2", area, ABINS)):
            for lo, hi, name in bins:
                s = (val >= lo) & (val < hi)
                rows.append(dict(base, kind=kind, bin=name, n=int(s.sum()), acc_bin=float(ok[s].mean()) if s.any() else None))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=2); A = ap.parse_args()
    reg = yaml.safe_load(open(os.path.join(ROOT, "configs", "datasets.yaml")))["datasets"]
    grp = {(ds, str(s)): (m.get("donor") if ds == "dlpfc" else ds) for ds, c in reg.items() if ds in ("dlpfc", "merfish", "brca", "stereo")
           for s, m in c["sections"].items()}
    jobs = [(ds, s, sd) for (ds, s) in grp for sd in (0, 1, 2)]
    rows = []
    with ProcessPoolExecutor(A.workers) as ex:
        for r in ex.map(job, jobs):
            rows += r
    df = pd.DataFrame(rows); df["group"] = [grp[(d, s)] for d, s in zip(df.dataset, df.section)]
    df.to_csv(os.path.join(ROOT, "results", "v6_boundary_physical.csv"), index=False)
    out = {}
    for kind, bins in (("distance_um", DBINS), ("area_mm2", ABINS)):
        x = df[df.kind == kind].dropna(subset=["acc_bin"])
        w = x.pivot_table(index=["group", "section", "seed", "bin"], columns="method", values="acc_bin").dropna()
        w["eff"] = w["linear_diffusion"] - w["pca_gmm"]
        g = w.groupby(["group", "section", "bin"]).eff.mean().groupby(["bin", "group"]).mean().unstack()
        n = df[(df.kind == kind) & (df.method == "linear_diffusion") & (df.seed == 0)].groupby("bin").n.sum()
        out[kind] = {b: dict(per_group=g.loc[b].dropna().round(4).to_dict(), group_mean=float(g.loc[b].dropna().mean()),
                             n_groups=int(g.loc[b].notna().sum()), n_spots=int(n.get(b, 0))) for _, _, b in bins if b in g.index}
    s0 = df[(df.seed == 0) & (df.method == "linear_diffusion")].drop_duplicates(["dataset", "section"])
    out["scale"] = s0.groupby("dataset")[["spacing_um", "knn6_um", "section_mm2"]].median().round(2).to_dict(orient="index")
    json.dump(out, open(os.path.join(ROOT, "results", "v6_boundary_physical.json"), "w"), indent=1)
    with open(os.path.join(ROOT, "results", "supp", "v6_bound_physical.tex"), "w") as fh:
        fh.write("\\begin{tabular}{ll" + "r" * 7 + "}\\toprule\nMeasure & Bin & " + " & ".join(GN.get(g, g) for g in GORD) + " & Group mean (spots) \\\\\\midrule\n")
        for kind, bins, lab in (("distance_um", DBINS, "Distance to boundary ($\\mu$m)"), ("area_mm2", ABINS, "Domain area (mm$^2$)")):
            for i, (_, _, b) in enumerate(bins):
                v = out[kind].get(b)
                if not v:
                    continue
                fh.write(f"{lab if i == 0 else ''} & {b.replace('<=', '$\\le$').replace('<', '$<$').replace('>', '$>$')} & "
                         + " & ".join(f"{v['per_group'][g]:+.3f}" if g in v["per_group"] else "--" for g in GORD) + f" & {v['group_mean']:+.3f} ({v['n_spots']:,}) \\\\\n")
        fh.write("\\bottomrule\\end{tabular}\n")
    print(json.dumps(out, indent=1))
