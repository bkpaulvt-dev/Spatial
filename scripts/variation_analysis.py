"""Manuscript V11 (docs/plans/plan_variation.md, written before any result): N1 variance shares, N2 pairs that swap order,
N3 rank stability against the number of starts. Existing records only.

Inputs
  results/cs_fits.csv                    crossed: 9 methods x 7 sections x 5 training seeds x 20 single starts (Gaussian mixture, k-means)
  results/v9_b4a/starts.jsonl            the 63 seed-0 embeddings of the crossed design x 200 single starts (ARI, log-likelihood)
  results/clustering_lottery.jsonl       336 seed-0 embeddings x 20 single starts
  results/mclust_seed_g*.csv (kind seed) 336 seed-0 embeddings x 10 R mclust seeds
  scripts/v10_unscaled.py load()         336 seed-0 embeddings x 4 clusterers x 2 scalings (re-clustering)
  results/variation/lme4_*.csv       lme4 check of Model A (scripts/variation_lme4_check.R; optional)
Outputs
  results/variation/summary.json, results/supp/{shares,swaps,starts}.tex; run() returns macros without the vn prefix.
    python scripts/variation_analysis.py      (writes results/paper_macros_variation.tex together with scripts/marker_analysis.py, see variation_macros.py)
"""
import itertools, json, os, sys
import numpy as np, pandas as pd
from scipy.stats import kendalltau, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path[:0] = [ROOT, HERE]
from v9_analysis import grp, PLAIN  # noqa: E402
import v10_unscaled as U  # noqa: E402

R = lambda *p: os.path.join(ROOT, "results", *p)
OUTD = R("variation")
LEARNED = ["histar", "graphst", "stagate", "spaceflow"]
NS = [1, 3, 5, 10, 20, 50]
NDRAW, NBOOT, NPICK = 500, 2000, 1000
CLUS = {"gmm_raw": ("gmm", "U"), "kmeans50_raw": ("kmeans", "U"), "leiden_raw": ("leiden", "U"), "mclust_raw": ("mclust", "U"),
        "gmm_z": ("gmm", "Z"), "kmeans50": ("kmeans", "Z"), "leiden": ("leiden", "Z"), "mclust": ("mclust", "Z")}


def jl(p):
    return [json.loads(l) for l in open(p)]


def gmean(per_section):
    """per_section: dict (group, section) -> value; equal-weight mean over groups of the mean over sections (NaN skipped)."""
    s = pd.Series({k: v for k, v in per_section.items() if v is not None and np.isfinite(v)}, dtype=float)
    if s.empty:
        return float("nan")
    return float(s.groupby(level=0).mean().mean())


# ---------------------------------------------------------------- N1, Model A (noise): balanced nested random-effects ANOVA
def model_a(df):
    """df: section, method, seed, start, ari (balanced). Expected-mean-square estimates of the components."""
    y = df.set_index(["section", "method", "seed", "start"]).ari.sort_index()
    S, M, T, Rr = (df[c].nunique() for c in ("section", "method", "seed", "start"))
    assert len(y) == S * M * T * Rr, "crossed design not balanced"
    y = y.to_numpy().reshape(S, M, T, Rr)
    gm = y.mean(); ya = y.mean((1, 2, 3)); yb = y.mean((0, 2, 3)); yab = y.mean((2, 3)); yabc = y.mean(3)
    ms = dict(A=M * T * Rr * ((ya - gm) ** 2).sum() / (S - 1),
              B=S * T * Rr * ((yb - gm) ** 2).sum() / (M - 1),
              AB=T * Rr * ((yab - ya[:, None] - yb[None, :] + gm) ** 2).sum() / ((S - 1) * (M - 1)),
              C=Rr * ((yabc - yab[:, :, None]) ** 2).sum() / (S * M * (T - 1)),
              E=((y - yabc[..., None]) ** 2).sum() / (S * M * T * (Rr - 1)))
    raw = dict(section=(ms["A"] - ms["AB"]) / (M * T * Rr), method=(ms["B"] - ms["AB"]) / (S * T * Rr),
               method_section=(ms["AB"] - ms["C"]) / (T * Rr), seed=(ms["C"] - ms["E"]) / Rr, start=ms["E"])
    comp = {k: max(v, 0.0) for k, v in raw.items()}
    within = ["method", "method_section", "seed", "start"]
    tot = sum(comp[k] for k in within)
    per = {}
    for s in range(S):                                   # per section: method + seed within method + start
        ys = y[s]; g = ys.mean(); b = ys.mean((1, 2)); bc = ys.mean(2)
        msb = T * Rr * ((b - g) ** 2).sum() / (M - 1); msc = Rr * ((bc - b[:, None]) ** 2).sum() / (M * (T - 1))
        mse = ((ys - bc[..., None]) ** 2).sum() / (M * T * (Rr - 1))
        c = dict(method=max((msb - msc) / (T * Rr), 0), seed=max((msc - mse) / Rr, 0), start=mse)
        t = sum(c.values()); per[s] = {k: v / t for k, v in c.items()}
    secs = sorted(df.section.unique())
    return dict(n=dict(sections=S, methods=M, seeds=T, starts=Rr), components=comp, raw=raw,
                negative=[k for k, v in raw.items() if v < 0], share={k: comp[k] / tot for k in within},
                per_section={secs[s]: v for s, v in per.items()})


def best_of_blocks(d, k=5):
    """The 20 single starts of each embedding in disjoint blocks of k (in the recorded order); the best-likelihood fit of each block."""
    d = d.copy(); d["start"] = d.start.rank(method="dense").astype(int).sub(1) // k
    g = ["dataset", "section", "method", "seed", "start"]
    return d.loc[d.groupby(g).objective.idxmax()].reset_index(drop=True)


# ---------------------------------------------------------------- N1, Model B (protocol): balanced ANOVA sums of squares
def model_b_shares(y, w):
    """y: array [S, M, C, Z]; w: section weights (sum 1). Shares of the weighted within-section sum of squares."""
    w = w / w.sum(); W = w[:, None, None, None]
    ys = y.mean((1, 2, 3)); gm = (w * ys).sum()
    ym = (W * y).sum(0).mean((1, 2)); yc = (W * y).sum(0).mean((0, 2)); yz = (W * y).sum(0).mean((0, 1))
    ymc = (W * y).sum(0).mean(2); ymz = (W * y).sum(0).mean(1); ysm = y.mean((2, 3))
    within = (W * (y - ys[:, None, None, None]) ** 2).sum() / np.prod(y.shape[1:])
    ss = dict(method=((ym - gm) ** 2).mean(), clusterer=((yc - gm) ** 2).mean(), scaling=((yz - gm) ** 2).mean(),
              method_clusterer=((ymc - ym[:, None] - yc[None, :] + gm) ** 2).mean(),
              method_scaling=((ymz - ym[:, None] - yz[None, :] + gm) ** 2).mean(),
              method_section=(w[:, None] * (ysm - ys[:, None] - ym[None, :] + gm) ** 2).sum() / y.shape[1])
    ss["residual"] = within - sum(ss.values())
    assert ss["residual"] > -1e-12, "decomposition not orthogonal"
    sh = {k: v / within for k, v in ss.items()}
    sh["protocol"] = sh["clusterer"] + sh["scaling"] + sh["method_clusterer"] + sh["method_scaling"]
    return sh


def model_b(sec, meths=None, cls=None, nboot=NBOOT, seed=0):
    d = sec[sec.clusterer.isin(cls or list(CLUS))].copy()
    if meths:
        d = d[d.method.isin(meths)]
    d["alg"] = [CLUS[c][0] for c in d.clusterer]; d["scal"] = [CLUS[c][1] for c in d.clusterer]
    keys = sorted(set(zip(d.group, d.dataset, d.section)))
    piv = d.pivot_table(index=["group", "dataset", "section"], columns=["method", "alg", "scal"], values="ARI").loc[keys]
    assert not piv.isna().any().any(), "re-clustering records incomplete"
    M, C = d.method.nunique(), d.alg.nunique()
    y = piv.to_numpy().reshape(len(keys), M, C, 2)
    gr = np.array([k[0] for k in keys]); groups = sorted(set(gr)); ng = {g: int((gr == g).sum()) for g in groups}
    w_eq = np.array([1.0 / ng[g] for g in gr])
    point = model_b_shares(y, w_eq); unw = model_b_shares(y, np.ones(len(keys)))
    rng = np.random.default_rng(seed); boots = []
    idx = {g: np.where(gr == g)[0] for g in groups}
    for _ in range(nboot):
        pick = rng.choice(groups, size=len(groups), replace=True)
        ii = np.concatenate([idx[g] for g in pick]); ww = np.concatenate([np.full(ng[g], 1.0 / ng[g]) for g in pick])
        boots.append(model_b_shares(y[ii], ww))
    ci = {k: [float(np.percentile([b[k] for b in boots], q)) for q in (2.5, 97.5)] for k in point}
    return dict(n=dict(sections=len(keys), groups=len(groups), methods=M, clusterers=C, values=int(y.size)),
                share=point, ci=ci, share_section_weighted=unw)


# ---------------------------------------------------------------- N2, pairs that swap order
def swap_rate(x, y):
    """P(sign of x-y differs between two repeats using distinct draws i!=k, j!=l); ties are no swap."""
    x = np.asarray(x, float); y = np.asarray(y, float); nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return float("nan")
    G = (x[:, None] > y[None, :]).astype(float); L = (x[:, None] < y[None, :]).astype(float)
    tot = G.sum() * L.sum() - (G.sum(1) * L.sum(1)).sum() - (G.sum(0) * L.sum(0)).sum()
    return float(2 * tot / (nx * (nx - 1) * ny * (ny - 1)))


def pair_rates(values, bench, keys_by_section, close=0.05):
    """values: (dataset, section, method) -> array; bench: same keys -> benchmark ARI. Returns all-pair and close-pair group means."""
    allp, clp, far, ncl, npair = {}, {}, {}, 0, 0
    for (g, ds, s), meths in keys_by_section.items():
        r_all, r_cl, r_far = [], [], []
        for a, b in itertools.combinations(sorted(meths), 2):
            ka, kb = (ds, s, a), (ds, s, b)
            if ka not in values or kb not in values:
                continue
            r = swap_rate(values[ka], values[kb]); r_all.append(r); npair += 1
            if abs(bench[ka] - bench[kb]) < close:
                r_cl.append(r); ncl += 1
            else:
                r_far.append(r)
        allp[(g, s)] = np.mean(r_all) if r_all else None; clp[(g, s)] = np.mean(r_cl) if r_cl else None
        far[(g, s)] = np.mean(r_far) if r_far else None
    return dict(all=gmean(allp), close=gmean(clp), far=gmean(far), n_pairs=npair, n_close=ncl, n_far=npair - ncl)


def order_differs(a_vals, b_vals, bench, keys_by_section, close=0.05):
    """share of pairs whose order differs between two single values per embedding (a vs b)."""
    allp, clp, far = {}, {}, {}
    for (g, ds, s), meths in keys_by_section.items():
        r_all, r_cl, r_far = [], [], []
        for m1, m2 in itertools.combinations(sorted(meths), 2):
            k1, k2 = (ds, s, m1), (ds, s, m2)
            da, db = a_vals[k1] - a_vals[k2], b_vals[k1] - b_vals[k2]
            f = float(da * db < 0); r_all.append(f)
            (r_cl if abs(bench[k1] - bench[k2]) < close else r_far).append(f)
        allp[(g, s)] = np.mean(r_all); clp[(g, s)] = np.mean(r_cl) if r_cl else None; far[(g, s)] = np.mean(r_far) if r_far else None
    return dict(all=gmean(allp), close=gmean(clp), far=gmean(far))


def best_of(ari, ll, sets):
    """sets: [n_sets, k] indices; ARI of the highest log-likelihood fit in each set."""
    return ari[sets[np.arange(len(sets)), np.argmax(ll[sets], axis=1)]]


def n2(st200, st20, rseed, train, rec, rng, train_mean):
    out = {}
    cross_keys = {}
    for k in st200:
        ds, s, m = k; cross_keys.setdefault((grp(ds, s), ds, s), []).append(m)
    all_keys = {}
    for k in st20:
        ds, s, m = k; all_keys.setdefault((grp(ds, s), ds, s), []).append(m)
    bench = {k: v["gmm_raw"] for k, v in rec.items()}
    picks = {}
    for k, r in st200.items():
        sets = np.array([rng.choice(len(r["ari"]), 20, replace=False) for _ in range(NPICK)])
        picks[k] = best_of(r["ari"], r["ll"], sets)
    srcs_cross = dict(single_starts={k: v["ari"] for k, v in st200.items()}, best_of_20=picks,
                      r_seeds={k: rseed[k] for k in st200}, training_seeds={k: train[k] for k in st200})
    srcs_all = dict(single_starts={k: v for k, v in st20.items()}, r_seeds={k: rseed[k] for k in st20})
    srcs_cross["training_seeds_start_mean"] = {k: train_mean[k] for k in st200}      # ARI of a training seed = mean over its 20 starts
    sub = lambda keys, f: {k: v for k, v in ((k, f(k, v)) for k, v in keys.items()) if v}
    no_star = lambda k, v: None if k[1] == "starmap" else v                          # R mclust uses every cell there: its seed has no effect
    learned = lambda k, v: [m for m in v if m in LEARNED]
    sets = (("crossed", srcs_cross, cross_keys), ("all", srcs_all, all_keys), ("crossed_learned", srcs_cross, sub(cross_keys, learned)),
            ("crossed_no_starmap", srcs_cross, sub(cross_keys, no_star)), ("all_no_starmap", srcs_all, sub(all_keys, no_star)),
            ("crossed_learned_no_starmap", srcs_cross, sub(sub(cross_keys, learned), no_star)))
    for name, srcs, keys in sets:
        res = {src: pair_rates(vals, bench, keys) for src, vals in srcs.items()}
        others = [c for c in CLUS if c != "gmm_raw"]
        oc = {c: order_differs({k: rec[k]["gmm_raw"] for k in rec}, {k: rec[k][c] for k in rec}, bench, keys) for c in others}
        res["other_clusterer"] = dict(all=float(np.mean([v["all"] for v in oc.values()])),
                                      close=float(np.mean([v["close"] for v in oc.values()])),
                                      far=float(np.mean([v["far"] for v in oc.values()])), per=oc)
        sc = {u: order_differs({k: rec[k][u] for k in rec}, {k: rec[k][U.PAIR[u]] for k in rec}, bench, keys) for u in U.UNS}
        res["scaling"] = dict(all=float(np.mean([v["all"] for v in sc.values()])),
                              close=float(np.mean([v["close"] for v in sc.values()])),
                              far=float(np.mean([v["far"] for v in sc.values()])), per=sc)
        out[name] = res
    c = out["crossed"]; ref = c["training_seeds"]["close"]
    rr = lambda a: round(100 * a)                                     # the printed (rounded) rates, so that the ratio can be checked from them
    out["reading"] = dict(ratio_single=c["single_starts"]["close"] / ref, ratio_r=c["r_seeds"]["close"] / ref,
                          ratio_single_all=c["single_starts"]["all"] / c["training_seeds"]["all"],
                          ratio_r_all=c["r_seeds"]["all"] / c["training_seeds"]["all"],
                          ratio_single_printed=rr(c["single_starts"]["close"]) / rr(ref), ratio_r_printed=rr(c["r_seeds"]["close"]) / rr(ref))
    out["reading"]["clustering_as_much_as_training"] = bool(max(out["reading"]["ratio_single"], out["reading"]["ratio_r"]) >= 0.8)
    return out


# ---------------------------------------------------------------- N3, rank stability against the number of starts
def n3(st200, train, rng):
    by_sec = {}
    for k in st200:
        ds, s, m = k; by_sec.setdefault((grp(ds, s), ds, s), []).append(m)
    res = {}
    for n in NS:
        kt, top, per_draw = {}, {}, {}
        for (g, ds, s), meths in by_sec.items():
            meths = sorted(meths); a = np.zeros((NDRAW, len(meths))); b = np.zeros_like(a)
            for j, m in enumerate(meths):
                r = st200[(ds, s, m)]; perm = np.array([rng.permutation(len(r["ari"]))[:2 * n] for _ in range(NDRAW)])
                a[:, j] = best_of(r["ari"], r["ll"], perm[:, :n]); b[:, j] = best_of(r["ari"], r["ll"], perm[:, n:])
            taus = [kendalltau(a[i], b[i])[0] for i in range(NDRAW)]
            kt[(g, s)] = float(np.nanmean(taus)); top[(g, s)] = float(np.mean(a.argmax(1) == b.argmax(1))); per_draw[(g, s)] = taus
        draws = [gmean({k: v[i] for k, v in per_draw.items()}) for i in range(NDRAW)]     # equal-group mean of one draw
        res[n] = dict(kendall=gmean(kt), top1=gmean(top), per_section={f"{g}|{s}": kt[(g, s)] for g, s in kt},
                      band=[float(np.percentile(draws, q)) for q in (2.5, 25, 75, 97.5)])
    kt, top, rho = {}, {}, []
    seeds = sorted({len(v) for v in train.values()})
    T = seeds[0]
    for (g, ds, s), meths in by_sec.items():
        meths = sorted(meths); v = np.array([train[(ds, s, m)] for m in meths])       # [methods, seeds]
        kk = [kendalltau(v[:, i], v[:, j])[0] for i, j in itertools.combinations(range(T), 2)]
        tt = [float(v[:, i].argmax() == v[:, j].argmax()) for i, j in itertools.combinations(range(T), 2)]
        kt[(g, s)] = float(np.nanmean(kk)); top[(g, s)] = float(np.mean(tt))
    meths = sorted({k[2] for k in train})
    overall = {i: [np.mean([train[(ds, s, m)][i] for (g, ds, s) in by_sec]) for m in meths] for i in range(T)}
    for i, j in itertools.combinations(range(T), 2):
        rho.append(float(spearmanr(overall[i], overall[j])[0]))
    kk_pairs = [gmean({(g, s): kendalltau(np.array([train[(ds, s, m)][i] for m in sorted(mm)]), np.array([train[(ds, s, m)][j] for m in sorted(mm)]))[0]
                       for (g, ds, s), mm in by_sec.items()}) for i, j in itertools.combinations(range(T), 2)]
    ref = dict(kendall=gmean(kt), top1=gmean(top), per_section={f"{g}|{s}": kt[(g, s)] for g, s in kt}, kendall_pairs=kk_pairs,
               overall_spearman=dict(min=min(rho), median=float(np.median(rho)), max=max(rho), all=rho, seeds_0_1=rho[0]))
    reach = [n for n in NS if res[n]["kendall"] >= ref["kendall"]]
    return dict(by_n={str(n): v for n, v in res.items()}, training_seeds=ref, n_reach=reach[0] if reach else None)


# ---------------------------------------------------------------- item 10: Supplementary Table S11 with a per-embedding training-seed reference
def s11():
    """V9 B4a (scripts/v9_analysis.py b4a, same draws: default_rng(0), 50 random sets of 20 per embedding in file order) with the last
    column compared with the training-seed SD of the same method and section (results/cs_summary.json, Gaussian mixture,
    between_sd_corrected; its group mean is the 0.013 of the text) instead of the pooled 0.013."""
    from v9_analysis import NAME, DSN
    rows = jl(R("v9_b4a", "starts.jsonl")); rng = np.random.default_rng(0); res = []
    cs = pd.DataFrame(json.load(open(R("cs_summary.json")))); cs = cs[cs.clusterer == "gmm"]
    ref = {(r.dataset, str(r.section), r.method): r.between_sd_corrected for r in cs.itertuples()}
    for r in rows:
        a, ll = np.array(r["ari"]), np.array(r["loglik"])
        rand = [a[idx][np.argmax(ll[idx])] for idx in (rng.choice(len(a), 20, replace=False) for _ in range(50))]
        disj = [a[i * 20:(i + 1) * 20][np.argmax(ll[i * 20:(i + 1) * 20])] for i in range(len(a) // 20)]
        res.append(dict(dataset=r["dataset"], section=str(r["section"]), method=r["method"], single_sd=float(a.std(ddof=1)),
                        proto_sd=float(np.std(rand, ddof=1)), proto_range=float(np.ptp(rand)), proto_sd_disjoint=float(np.std(disj, ddof=1)),
                        seed_sd=ref[(r["dataset"], str(r["section"]), r["method"])]))
    d = pd.DataFrame(res); d["above"] = d.proto_sd > d.seed_sd
    f3 = lambda x: f"{x:.3f}"
    L = [r"\begin{tabular}{lrrrrrrr}\toprule",
         r"Method & Embeddings & \shortstack{SD, single\\start (200)} & \shortstack{SD, best of 20\\(50 random sets)} & "
         r"\shortstack{Range, best of 20\\(50 random sets)} & \shortstack{SD, best of 20\\(10 disjoint sets)} & "
         r"\shortstack{SD between\\training seeds} & \shortstack{Best of 20 above\\training seeds} \\\midrule"]
    row = lambda nm, g: (f"{nm} & {len(g)} & {f3(g.single_sd.mean())} & {f3(g.proto_sd.mean())} & {f3(g.proto_range.mean())} & "
                         f"{f3(g.proto_sd_disjoint.mean())} & {f3(g.seed_sd.mean())} & {int(g.above.sum())} \\\\")
    for m, g in sorted(d.groupby("method"), key=lambda t: -t[1].proto_sd.mean()):
        L.append(row(NAME[m], g))
    L.append(r"\midrule")
    for ds, g in d.groupby("dataset", sort=False):
        L.append(row(r"\emph{" + DSN[ds] + "}", g))
    L.append(r"\midrule" + row(r"\emph{All}", d))
    L.append(r"\midrule\multicolumn{8}{l}{For comparison (Supplementary Table~\STcs): SD over single starts 0.045; over ten R mclust seeds 0.031; "
             r"between training seeds 0.013 (mean of group means).} \\")
    L.append(r"\bottomrule\end{tabular}")
    open(R("supp", "protocol_sd.tex"), "w").write("\n".join(L) + "\n")
    det = d[d.seed_sd == 0]
    return dict(n=int(len(d)), n_above=int(d.above.sum()), n_zero_seed_sd=int(len(det)), zero_seed_sd_methods=sorted(set(det.method)),
                n_learned=int(d.method.isin(LEARNED).sum()), n_above_learned=int(d[d.method.isin(LEARNED)].above.sum()),
                n_above_nonzero=int(d[d.seed_sd > 0].above.sum()), n_nonzero=int((d.seed_sd > 0).sum()))


# ---------------------------------------------------------------- records
def records():
    cs = pd.read_csv(R("cs_fits.csv"), dtype={"section": str})
    cs["group"] = [grp(d, s) for d, s in zip(cs.dataset, cs.section)]
    g = cs[cs.clusterer == "gmm"]
    best = g.loc[g.groupby(["dataset", "section", "method", "seed"]).objective.idxmax()]
    train = {k: v.sort_values("seed").ari.to_numpy() for k, v in best.groupby(["dataset", "section", "method"])}
    train_mean = {k: v.sort_index().to_numpy() for k, v in ((k, v.groupby("seed").ari.mean()) for k, v in g.groupby(["dataset", "section", "method"]))}
    st200 = {(r["dataset"], str(r["section"]), r["method"]): dict(ari=np.array(r["ari"]), ll=np.array(r["loglik"]))
             for r in jl(R("v9_b4a", "starts.jsonl"))}
    st20 = {(r["dataset"], str(r["slice"]), r["method"]): np.array([f["ARI"] for f in r["fits"]]) for r in jl(R("clustering_lottery.jsonl"))}
    m = pd.concat([pd.read_csv(R(f"mclust_seed_g{i}.csv"), dtype={"slice": str}) for i in range(1, 7)])
    m = m[m.kind == "seed"]
    dup = m[m.duplicated(["dataset", "slice", "method", "rep"], keep=False)]
    assert dup.groupby(["dataset", "slice", "method", "rep"]).ARI.agg(lambda a: a.max() - a.min()).max() < 1e-12, "duplicates differ"
    m = m.drop_duplicates(["dataset", "slice", "method", "rep"])
    rseed = {k: v.sort_values("rep").ARI.to_numpy() for k, v in m.groupby(["dataset", "slice", "method"])}
    sec, _, _ = U.load()
    rec = {k: v.set_index("clusterer").ARI.to_dict() for k, v in sec.groupby(["dataset", "section", "method"])}
    rec = {k: v for k, v in rec.items() if all(c in v for c in CLUS)}
    return cs, train, st200, st20, rseed, rec, sec, train_mean


def run():
    cs, train, st200, st20, rseed, rec, sec, train_mean = records()
    assert len(st200) == 63 and len(st20) == 336 and len(rseed) == 336 and len(rec) == 336, (len(st200), len(st20), len(rseed), len(rec))
    assert all(len(v) == 10 for v in rseed.values()) and all(len(v) == 5 for v in train.values())
    rng = np.random.default_rng(11)
    out = dict(plan="docs/plans/plan_variation.md")
    A = {}
    for clu in ("gmm", "kmeans"):
        d = cs[cs.clusterer == clu]
        A[clu] = dict(all=model_a(d), learned=model_a(d[d.method.isin(LEARNED)]))
    b5 = best_of_blocks(cs[cs.clusterer == "gmm"])
    A["gmm_best5"] = dict(all=model_a(b5), learned=model_a(b5[b5.method.isin(LEARNED)]))
    lme = {}
    for f in ("all", "learned"):
        p = os.path.join(OUTD, f"lme4_gmm_{f}.csv")
        if os.path.exists(p):
            v = pd.read_csv(p).set_index("component").vcov.to_dict(); lme[f] = v
    A["lme4_gmm"] = lme
    out["model_a"] = A
    B = dict(all=model_b(sec), no_leiden=model_b(sec, cls=[c for c in CLUS if CLUS[c][0] != "leiden"]),
             learned=model_b(sec, meths=LEARNED))
    for k in ("no_leiden", "learned"):
        B[k]["max_shift_points"] = float(100 * max(abs(B[k]["share"][x] - B["all"]["share"][x]) for x in ("method", "protocol", "method_section")))
    sb = B["all"]["share"]
    B["reading"] = "same order: protocol is the headline" if sb["protocol"] >= 0.5 * sb["method"] else (
        "method share more than twice the protocol share" if sb["method"] > 2 * sb["protocol"] else "between")
    out["model_b"] = B
    out["n2"] = n2(st200, st20, rseed, train, rec, rng, train_mean)
    out["n3"] = n3(st200, train, rng)
    out["s11"] = s11()
    os.makedirs(OUTD, exist_ok=True)
    json.dump(out, open(os.path.join(OUTD, "summary.json"), "w"), indent=1, default=float)
    tables(out)
    return out


# ---------------------------------------------------------------- tables
p0 = lambda x: f"{100 * x:.0f}"
p1 = lambda x: f"{100 * x:.1f}"
f2 = lambda x: f"{x:.2f}"


SECNAME = {"151507": "All 9, DLPFC 151507", "151669": "All 9, DLPFC 151669", "151673": "All 9, DLPFC 151673", "20180419_BZ9_control": "All 9, STARmap BZ9",
           "-0.14": "All 9, MERFISH $-0.14$", "block_a_1": "All 9, breast cancer", "E9.5_E1S1": r"All 9, Stereo-seq E9.5\_E1S1"}


def tables(o):
    A, B = o["model_a"], o["model_b"]
    L = [r"\begin{tabular}{llrrrrr}\toprule",
         r"Model & Methods & Method & Method $\times$ section & Training seed & Clustering start & Section$^a$ \\\midrule"]
    for clu, cname in (("gmm", "Gaussian mixture"), ("gmm_best5", "Gaussian mixture, best of 5 starts$^b$"), ("kmeans", "$k$-means")):
        for sub, sname in (("all", "All 9"), ("learned", "4 learned")):
            a = A[clu][sub]; s = a["share"]
            assert not a["negative"], (clu, sub, a["negative"])      # no component was set to zero
            L.append(f"A, {cname} & {sname} & {p0(s['method'])} & {p0(s['method_section'])} & {p0(s['seed'])} & {p0(s['start'])} & "
                     f"{a['components']['section'] / sum(a['components'][k] for k in s):.1f} \\\\")
    L.append(r"\midrule & & \multicolumn{2}{c}{Method (with method $\times$ section)} & Training seed & Clustering start & \\\midrule")
    per = A["gmm"]["all"]["per_section"]
    for s in sorted(per, key=lambda s: list(SECNAME).index(s)):
        v = per[s]; L.append(f"A, one section & {SECNAME[s]} & \\multicolumn{{2}}{{c}}{{{p0(v['method'])}}} & {p0(v['seed'])} & {p0(v['start'])} & \\\\")
    L += [r"\midrule", r" & & Method & Method $\times$ section & Protocol$^c$ & Residual$^d$ & \\\midrule"]
    for sub, sname in (("all", "All 14"), ("no_leiden", "All 14, no Leiden"), ("learned", "4 learned")):
        b = B[sub]; s, ci = b["share"], b["ci"]
        cell = lambda k: f"{p0(s[k])} ({p0(ci[k][0])}--{p0(ci[k][1])})"
        L.append(f"B & {sname} & {cell('method')} & {cell('method_section')} & {cell('protocol')} & {cell('residual')} & \\\\")
    b = B["all"]["share"]
    L.append(r"\midrule\multicolumn{7}{l}{Protocol terms, all 14 methods: clusterer " + p0(b["clusterer"]) + ", scaling " + p0(b["scaling"])
             + r", method $\times$ clusterer " + p0(b["method_clusterer"]) + r", method $\times$ scaling " + p0(b["method_scaling"]) + r"} \\")
    L.append(r"\bottomrule\end{tabular}")
    open(R("supp", "shares.tex"), "w").write("\n".join(L) + "\n")

    N = o["n2"]
    rows = [("single_starts", "", "Single starts"), ("best_of_20", "", "Best of 20 starts"), ("r_seeds", "", "R mclust seeds"),
            ("r_seeds", "_no_starmap", "R mclust seeds, without STARmap$^a$"), ("training_seeds", "", "Training seeds (best of 20 starts each)"),
            ("training_seeds_start_mean", "", "Training seeds (ARI averaged over 20 starts)$^b$"), ("other_clusterer", "", "Other clusterer (mean of 7)"),
            ("scaling", "", "Unchanged against z-scored (mean of 4)")]
    cols = ["crossed", "crossed_learned", "all"]
    L = [r"\begin{tabular}{lrrrrrrrrr}\toprule",
         r" & \multicolumn{3}{c}{Crossed set (9 methods, 7 sections)} & \multicolumn{3}{c}{4 learned methods, 7 sections} & \multicolumn{3}{c}{All (14 methods, 24 sections)} \\",
         r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}",
         r"Repeat that differs in" + r" & All pairs & Gap $<0.05$ & Gap $\geq0.05$" * 3 + r" \\\midrule"]
    for k, suf, name in rows:
        cells = []
        for c in cols:
            v = N[c + suf].get(k); cells += [p0(v[x]) for x in ("all", "close", "far")] if v else ["--"] * 3
        L.append(f"{name} & " + " & ".join(cells) + r" \\")
    cnt = lambda c: " & ".join(str(N[c]["single_starts"][x]) for x in ("n_pairs", "n_close", "n_far"))
    L.append(r"\midrule\emph{Pairs} & " + " & ".join(cnt(c) for c in cols) + r" \\")
    L.append(r"\emph{Pairs without STARmap} & " + " & ".join(cnt(c + "_no_starmap") for c in cols) + r" \\")
    L.append(r"\bottomrule\end{tabular}")
    open(R("supp", "swaps.tex"), "w").write("\n".join(L) + "\n")

    T = o["n3"]
    L = [r"\begin{tabular}{lrrr}\toprule", r"Starts per fit & Kendall $\tau$ between two fits & Range$^a$ & Same first method (\%) \\\midrule"]
    rng_ = lambda lo, hi: f"{f2(lo)}--{f2(hi)}"
    for n in NS:
        v = T["by_n"][str(n)]; L.append(f"{n} & {f2(v['kendall'])} & {rng_(v['band'][0], v['band'][3])} & {p0(v['top1'])} \\\\")
    r = T["training_seeds"]
    L.append(r"\midrule Two training seeds (best of 20 each) & " + f"{f2(r['kendall'])} & {rng_(min(r['kendall_pairs']), max(r['kendall_pairs']))} & {p0(r['top1'])} \\\\")
    L.append(r"\bottomrule\end{tabular}")
    open(R("supp", "starts.tex"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    o = run()
    A, B, N, T = o["model_a"], o["model_b"], o["n2"], o["n3"]
    for clu in ("gmm", "kmeans"):
        for sub in ("all", "learned"):
            print("A", clu, sub, {k: round(v, 3) for k, v in A[clu][sub]["share"].items()}, "neg:", A[clu][sub]["negative"])
    print("A per-section gmm all:", {s: {k: round(v, 2) for k, v in d.items()} for s, d in A["gmm"]["all"]["per_section"].items()})
    for k in ("all", "no_leiden", "learned"):
        print("B", k, {x: round(v, 3) for x, v in B[k]["share"].items()}, "CI protocol", [round(x, 3) for x in B[k]["ci"]["protocol"]],
              "unweighted", {x: round(v, 3) for x, v in B[k]["share_section_weighted"].items() if x in ("method", "protocol")})
    print("B reading:", B["reading"])
    for nm in ("crossed", "all"):
        print("N2", nm, {k: (round(v["all"], 3), round(v["close"], 3)) for k, v in N[nm].items()})
    print("N2 reading", N["reading"])
    print("N3", {n: (round(v["kendall"], 3), round(v["top1"], 3)) for n, v in T["by_n"].items()}, "ref",
          round(T["training_seeds"]["kendall"], 3), round(T["training_seeds"]["top1"], 3), "reach", T["n_reach"],
          "overall rho", T["training_seeds"]["overall_spearman"])
