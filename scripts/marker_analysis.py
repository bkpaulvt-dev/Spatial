"""Manuscript V11, N4 (docs/plans/plan_variation.md): marker genes after two clusterings of one embedding.

The 12 DLPFC sections, seed-0 embeddings of GraphST and STAGATE, R mclust EEE with set.seed(r), r = 1..10 (scripts/marker_mclust_refit.R).
Steps
  prep     write the seed-0 embeddings (results/v9_b1/embeddings.json -> .npz) as full-precision CSV to results/markers/csv
           (results/v10_recluster/csv_raw keeps 7 significant digits; the stored R-seed ARIs were fitted on full-precision CSVs)
  check    ARI of every refit against the manual layers, compared with results/mclust_seed_g*.csv (kind seed) to 1e-6
  markers  top-50 Wilcoxon markers per domain (counts per 10,000, log1p, genes in >= 10 spots); per pair of seeds: Hungarian matching
           of domains, Jaccard overlap of the top-50 sets per matched domain, mean over domains; per fit: overlap with the markers of
           the manual layers. Output results/markers/{pairs,fits}.csv, summary.json, results/supp/markers.tex
    python scripts/marker_analysis.py prep|check|markers
"""
import glob, itertools, json, os, sys
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
R = lambda *p: os.path.join(ROOT, "results", *p)
OUT = R("markers")
METHODS = ["graphst", "stagate"]
TOP, MIN_SPOTS, BINS = 50, 10, [0.05, 0.1]


def jobs():
    E = json.load(open(R("v9_b1", "embeddings.json")))
    return [r for r in E if r["dataset"] == "dlpfc" and r["method"] in METHODS]


def truth(sec):
    from spatialbench.data import load_section
    a = load_section("dlpfc", sec)
    y = a.obs["ground_truth"].to_numpy(dtype=object)
    keep = np.array([isinstance(v, str) for v in y])
    return a, y, keep


def prep():
    os.makedirs(os.path.join(OUT, "csv"), exist_ok=True)
    J = jobs(); assert len(J) == 24, len(J)
    for r in J:
        Z = np.load(os.path.join(ROOT, r["file"]))["emb"].astype(np.float64)
        assert Z.shape[0] == r["n"], (r, Z.shape)
        np.savetxt(os.path.join(OUT, "csv", f"dlpfc__{r['section']}__{r['method']}__k{r['K']}.csv"), Z, delimiter=",")
    print("wrote", len(J))


def labels(sec, m):
    p = os.path.join(OUT, "labels", f"dlpfc__{sec}__{m}.csv")
    return pd.read_csv(p).to_numpy() if os.path.exists(p) else None


def stored():
    s = pd.concat([pd.read_csv(R(f"mclust_seed_g{i}.csv"), dtype={"slice": str}) for i in range(1, 7)])
    s = s[(s.kind == "seed") & (s.dataset == "dlpfc") & s.method.isin(METHODS)].drop_duplicates(["slice", "method", "rep"])
    return {(r.slice, r.method, int(r.rep)): float(r.ARI) for r in s.itertuples()}


def check():
    st = stored(); rows = []
    for r in jobs():
        L = labels(r["section"], r["method"])
        if L is None:
            continue
        _, y, keep = truth(r["section"])
        for j in range(L.shape[1]):
            a = adjusted_rand_score(y[keep], L[keep, j])
            rows.append(dict(section=r["section"], method=r["method"], rep=j + 1, ari=a, stored=st[(r["section"], r["method"], j + 1)]))
    d = pd.DataFrame(rows); d["diff"] = (d.ari - d.stored).abs()
    d.to_csv(os.path.join(OUT, "refit_check.csv"), index=False)
    print(len(d), "fits; max |refit - stored| =", d["diff"].max(), "; n > 1e-6:", int((d["diff"] > 1e-6).sum()))
    return d


def top_markers(a, groups, min_cells=3):
    """a: normalised log1p AnnData (filtered genes); groups: array of labels (str) or None for spots left out."""
    import scanpy as sc
    keep = np.array([g is not None for g in groups])
    b = a[keep].copy(); b.obs["g"] = pd.Categorical([str(g) for g in groups[keep]])
    ok = b.obs["g"].value_counts(); ok = ok[ok >= min_cells].index.tolist()
    b = b[b.obs["g"].isin(ok)].copy(); b.obs["g"] = b.obs["g"].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(b, "g", method="wilcoxon", n_genes=TOP, use_raw=False)
    names = b.uns["rank_genes_groups"]["names"]
    return {g: set(names[g][:TOP]) for g in names.dtype.names}


def match(l1, l2):
    """Hungarian matching of labels l1 -> l2 on the contingency table (maximum overlap)."""
    u1, u2 = np.unique(l1), np.unique(l2)
    C = np.array([[np.sum((l1 == x) & (l2 == z)) for z in u2] for x in u1])
    i, j = linear_sum_assignment(-C)
    return {str(u1[a]): str(u2[b]) for a, b in zip(i, j)}


def overlap(m1, m2, mp):
    js = [len(m1[a] & m2[b]) / len(m1[a] | m2[b]) for a, b in mp.items() if a in m1 and b in m2]
    return float(np.mean(js)) if js else float("nan"), len(js)


def markers(part=None, nparts=None):
    """part/nparts: run every nparts-th section starting at part (two single-threaded jobs); summary() combines the parts."""
    import scanpy as sc
    sc.settings.verbosity = 0
    st = stored(); pairs, fits = [], []
    secs = sorted({r["section"] for r in jobs()})
    if part is not None:
        secs = secs[part::nparts]
    for sec in secs:
        a, y, keep = truth(sec)
        sc.pp.filter_genes(a, min_cells=MIN_SPOTS); sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        lay = top_markers(a, np.where(keep, y, None))
        for m in METHODS:
            L = labels(sec, m)
            mk = [top_markers(a, L[:, j].astype(object)) for j in range(L.shape[1])]
            ari = [adjusted_rand_score(y[keep], L[keep, j]) for j in range(L.shape[1])]
            for j in range(L.shape[1]):
                mp = match(L[keep, j].astype(str), y[keep].astype(str))
                o, nd = overlap(mk[j], lay, mp)
                fits.append(dict(section=sec, method=m, rep=j + 1, ari=ari[j], stored=st[(sec, m, j + 1)], layer_overlap=o, n_domains=nd))
            for i, j in itertools.combinations(range(L.shape[1]), 2):
                mp = match(L[:, i].astype(str), L[:, j].astype(str))
                o, nd = overlap(mk[i], mk[j], mp)
                pairs.append(dict(section=sec, method=m, rep_a=i + 1, rep_b=j + 1, ari_a=ari[i], ari_b=ari[j],
                                  ari_diff=abs(ari[i] - ari[j]), label_ari=adjusted_rand_score(L[:, i], L[:, j]),
                                  identical=bool(adjusted_rand_score(L[:, i], L[:, j]) == 1.0), jaccard=o, n_domains=nd))
            print(sec, m, "done", flush=True)
    P, F = pd.DataFrame(pairs), pd.DataFrame(fits)
    tag = "" if part is None else f"_part{part}"
    P.to_csv(os.path.join(OUT, f"pairs{tag}.csv"), index=False); F.to_csv(os.path.join(OUT, f"fits{tag}.csv"), index=False)
    if part is None:
        summarise(P, F)


def binof(x):
    return "<0.05" if x < BINS[0] else ("0.05-0.1" if x <= BINS[1] else ">0.1")


def summarise(P=None, F=None):
    if P is None:
        parts = sorted(glob.glob(os.path.join(OUT, "pairs_part*.csv")))
        if parts:                                                    # combine the parts into pairs.csv / fits.csv
            P = pd.concat([pd.read_csv(f, dtype={"section": str}) for f in parts]).sort_values(["section", "method", "rep_a", "rep_b"])
            F = pd.concat([pd.read_csv(f.replace("pairs_", "fits_"), dtype={"section": str}) for f in parts]).sort_values(["section", "method", "rep"])
            assert len(P) == 24 * 45 and len(F) == 24 * 10, (len(P), len(F))
            P.to_csv(os.path.join(OUT, "pairs.csv"), index=False); F.to_csv(os.path.join(OUT, "fits.csv"), index=False)
        else:
            P = pd.read_csv(os.path.join(OUT, "pairs.csv"), dtype={"section": str}); F = pd.read_csv(os.path.join(OUT, "fits.csv"), dtype={"section": str})
    P["bin"] = [binof(x) for x in P.ari_diff]
    b = {k: dict(n=int(len(v)), median=float(v.jaccard.median()), q1=float(v.jaccard.quantile(0.25)), q3=float(v.jaccard.quantile(0.75)))
         for k, v in P.groupby("bin")}
    rho = spearmanr(P.ari_diff, P.jaccard)
    lo, hi = b.get("<0.05", {}).get("median"), b.get(">0.1", {}).get("median")
    diff = (lo - hi) if lo is not None and hi is not None else None
    out = dict(n_pairs=int(len(P)), n_identical=int(P.identical.sum()), bins=b, spearman=dict(rho=float(rho[0]), p=float(rho[1])),
               median_jaccard=float(P.jaccard.median()), by_method={m: float(v.jaccard.median()) for m, v in P.groupby("method")},
               ari_diff=dict(median=float(P.ari_diff.median()), max=float(P.ari_diff.max())),
               layer_by_method={m: float(v.layer_overlap.median()) for m, v in F.groupby("method")},
               layer_overlap=dict(median=float(F.layer_overlap.median()), min=float(F.layer_overlap.min()), max=float(F.layer_overlap.max()),
                                  spearman_with_ari=float(spearmanr(F.ari, F.layer_overlap)[0])),
               refit_max_abs_diff=float((F.ari - F.stored).abs().max()),
               bin_median_difference=diff,
               reading=None if diff is None else ("ARI differences of this size overstate the practical difference" if abs(diff) < 0.05
                                                   else "the seed of the clustering step changes the genes a user would report"))
    json.dump(out, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    f2 = lambda x: f"{x:.2f}"
    q = lambda v: f"{len(v)} & {f2(v.median())} & {f2(v.quantile(0.25))}--{f2(v.quantile(0.75))} \\\\"
    L = [r"\begin{tabular}{lrrr}\toprule", r" & Pairs or fits & Median Jaccard (top 50) & Interquartile range \\\midrule",
         r"\multicolumn{4}{l}{\emph{Two fits of one embedding, by the ARI difference between them}} \\"]
    for k in ("<0.05", "0.05-0.1", ">0.1"):
        if k in b:
            L.append({"<0.05": "$<0.05$", "0.05-0.1": "0.05 to 0.1", ">0.1": "$>0.1$"}[k] + " & " + q(P[P.bin == k].jaccard))
    L.append("All pairs & " + q(P.jaccard))
    NM = dict(graphst="GraphST", stagate="STAGATE")
    L += [f"{NM[m]}, all pairs & " + q(P[P.method == m].jaccard) for m in METHODS]
    L.append(r"\midrule\multicolumn{4}{l}{\emph{One fit against the manual layers}} \\")
    L.append("All fits & " + q(F.layer_overlap))
    L += [f"{NM[m]} & " + q(F[F.method == m].layer_overlap) for m in METHODS]
    L.append(r"\bottomrule\end{tabular}")
    open(R("supp", "markers.tex"), "w").write("\n".join(L) + "\n")
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    if sys.argv[1] == "markers" and len(sys.argv) > 3:
        markers(int(sys.argv[2]), int(sys.argv[3]))
    else:
        {"prep": prep, "check": check, "markers": markers, "summary": summarise}[sys.argv[1]]()
