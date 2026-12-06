"""Manuscript V7, analysis B3: exact group-level sign-flip tests, Holm adjustment, power and the equivalence margin, for the primary
comparison (linear diffusion minus each comparator, matched clustering). Same run-level records and the same data-building code as
scripts/stats_cluster_aware.py (executed unchanged, as in v3_paired_effects.py); nothing is rerun.

Per comparator: per-section paired difference (seeds averaged within section) on the sections both completed, averaged within each group
(3 DLPFC donors, STARmap, MERFISH, breast cancer, Stereo-seq). Test statistic: the equal-weight mean of the group effects (the estimate of
Figure 2B). Exact two-sided sign-flip P over all 2^G sign patterns (G groups; smallest possible P = 2/2^G: 0.016 with 7 groups, 0.125
with 4). Holm adjustment over the 16 comparators. The same without the DLPFC donors (4 groups).
Power: group effects drawn as normal with the between-group SD of the comparisons (median over the 16), exact sign-flip test at two-sided
alpha 0.05 (unadjusted); the smallest mean difference detected with 80% power; and the number of groups needed to detect 0.03 with 80% power.
Equivalence: number of groups for which the 90% t interval of a zero difference fits within +-0.03 (half-width t(0.95, n-1) SD / sqrt(n)),
for the 25th and 75th percentile of the between-group SD.
Outputs: results/v7_exact_tests.json, results/supp/v7_exact.tex.   python scripts/v7_exact_tests.py
"""
import itertools, json, os
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
src = open(os.path.join(HERE, "stats_cluster_aware.py")).read()
ns = {"__file__": os.path.join(HERE, "stats_cluster_aware.py"), "__name__": "stats_v7"}
os.environ.pop("STATS_EXCLUDE", None); os.environ.pop("STATS_SOURCE", None)
exec(compile(src[:src.index("test_sec = SEC[")], "stats_cluster_aware.py", "exec"), ns)
SEC, series, ROB, LABEL, REF = ns["SEC"], ns["series"], ns["ROB"], ns["LABEL"], ns["REF"]
GROUP = {(d, s): c for d, s, c in zip(SEC.dataset, SEC.slice, SEC.cluster)}
R = lambda f: os.path.join(ROOT, "results", f)
S = json.load(open(R("stats_cluster_aware.json")))["comparisons"]
DLPFC_DONORS = {"Br5292", "Br5595", "Br8100"}


def signflip(x):
    x = np.asarray(x, float); obs = abs(x.mean())
    pats = np.array(list(itertools.product((1, -1), repeat=len(x))))
    return float(np.mean(np.abs((pats * x).mean(1)) >= obs - 1e-12))


def holm(p):
    p = np.asarray(p); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0.0
    for i, j in enumerate(o):
        run = max(run, min(1.0, (m - i) * p[j])); adj[j] = run
    return adj


ref = series(ROB[REF]); rows = []
for m, lab in LABEL.items():
    if m == REF or m not in ROB:
        continue
    s = series(ROB[m])
    if not s:
        continue
    g = {}
    for k in s:
        if k in ref:
            g.setdefault(GROUP[k], []).append(ref[k] - s[k])
    ge = {c: float(np.mean(v)) for c, v in g.items()}
    nd = {c: v for c, v in ge.items() if c not in DLPFC_DONORS}
    c95 = S[f"robust/{m}"]["ci95"]
    rows.append(dict(method=m, label=lab, groups=len(ge), group_effects=ge, delta=float(np.mean(list(ge.values()))), ci95=c95,
                     p=signflip(list(ge.values())), sd=float(np.std(list(ge.values()), ddof=1)) if len(ge) > 1 else None,
                     nodlpfc_groups=len(nd), nodlpfc_delta=float(np.mean(list(nd.values()))) if nd else None,
                     nodlpfc_p=signflip(list(nd.values())) if len(nd) > 1 else None,
                     nodlpfc_signs=f"{sum(v > 0 for v in nd.values())} of {len(nd)}" if nd else None))
adj = holm([r["p"] for r in rows])
for r, a in zip(rows, adj):
    r["p_holm"] = float(a)
k = [i for i, r in enumerate(rows) if r["nodlpfc_p"] is not None]
for i, a in zip(k, holm([rows[i]["nodlpfc_p"] for i in k])):
    rows[i]["nodlpfc_p_holm"] = float(a)

# power and equivalence (groups of the full analysis, 7 for all but BayesSpace)
sds = np.array([r["sd"] for r in rows if r["sd"] is not None and r["groups"] == 7]); sd = float(np.median(sds))
rng = np.random.default_rng(20261206)
pats7 = np.array(list(itertools.product((1, -1), repeat=7)))


def power(delta, n=7, sd=sd, reps=4000):
    pats = pats7 if n == 7 else np.array(list(itertools.product((1, -1), repeat=n)))
    x = rng.normal(delta, sd, (reps, n)); obs = np.abs(x.mean(1))
    null = np.abs(x @ pats.T / n)                                      # reps x 2^n
    p = (null >= obs[:, None] - 1e-12).mean(1)
    return float((p <= 0.05).mean())


grid = np.round(np.arange(0.01, 0.30, 0.005), 3)
pw = {float(d): power(d) for d in grid}
mde = next(d for d in grid if pw[float(d)] >= 0.8)
# groups to detect 0.03 with 80% power (normal approximation; the sign-flip test approaches it for many groups)
z = stats.norm.ppf(0.975) + stats.norm.ppf(0.8)
n03 = int(np.ceil((z * sd / 0.03) ** 2)); n05 = int(np.ceil((z * sd / 0.05) ** 2)); n02 = int(np.ceil((z * sd / 0.02) ** 2))


def n_equiv(s):
    for n in range(2, 2000):
        if stats.t.ppf(0.95, n - 1) * s / np.sqrt(n) <= 0.03:
            return n


q25, q75 = np.percentile(sds, [25, 75])
out = dict(rows=rows, sd_median=sd, sd_q25=float(q25), sd_q75=float(q75), power=pw, mde80=float(mde), n_groups_003=n03, n_groups_005=n05,
           n_groups_002=n02, n_equiv_q25=n_equiv(q25), n_equiv_q75=n_equiv(q75), n_equiv_median=n_equiv(sd),
           n_sig_holm=int(sum(r["p_holm"] < 0.05 for r in rows)), n_sig_raw=int(sum(r["p"] < 0.05 for r in rows)),
           min_p7=2 / 2 ** 7, min_p4=2 / 2 ** 4)
json.dump(out, open(R("v7_exact_tests.json"), "w"), indent=1)

# Supplementary table: group effects, one interval set (the primary bootstrap of Supplementary Table S6), exact P and Holm P
order = sorted(rows, key=lambda r: -r["delta"])
cols = ["Br5292", "Br5595", "Br8100", "starmap", "merfish", "brca", "stereo"]
names = {"starmap": "STARmap", "merfish": "MERFISH", "brca": "Breast", "stereo": "Stereo"}
with open(R("supp/v7_exact.tex"), "w") as fh:
    fh.write("\\begin{tabular}{l" + "r" * 7 + "lrrrl}\\toprule\nMethod & " + " & ".join(names.get(c, c) for c in cols)
             + " & $\\Delta$ (95\\% interval) & $P$ & $P_\\mathrm{Holm}$ & No DLPFC: $P$ & Signs \\\\\\midrule\n")
    for r in order:
        ge = r["group_effects"]
        fh.write(r["label"].replace("λ", "$\\lambda$") + " & " + " & ".join(f"{ge[c]:+.3f}" if c in ge else "n.a." for c in cols)
                 + f" & {r['delta']:+.3f} ({r['ci95'][0]:+.3f}, {r['ci95'][1]:+.3f}) & {r['p']:.3f} & {r['p_holm']:.3f} & "
                 + (f"{r['nodlpfc_p']:.3f}" if r["nodlpfc_p"] is not None else "n.a.") + f" & {r['nodlpfc_signs'] or 'n.a.'} \\\\\n")
    fh.write("\\bottomrule\\end{tabular}\n")
print(json.dumps({k: v for k, v in out.items() if k not in ("rows", "power")}, indent=1))
for r in order:
    print(f"{r['label']:<16} G={r['groups']} d={r['delta']:+.3f} p={r['p']:.4f} holm={r['p_holm']:.3f} noDLPFC d={r['nodlpfc_delta']} p={r['nodlpfc_p']} signs={r['nodlpfc_signs']}")
