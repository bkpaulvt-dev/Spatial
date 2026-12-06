"""Manuscript V8 numbers (prefix vz): written to results/paper_macros_v8.tex.
Sources: results/clustering_lottery.jsonl (SD over starts, mean two-start difference, best of 3/5 by ARI), results/supp/ari.tex and nmi.tex
(top-five agreement), results/v8_fig3_numbers.json (Figure 3), results/v8_figS_numbers.json (Supplementary Figure S4),
results/v8_fig2_numbers.json, results/stats_cluster_aware.json and run records (seed identity per method).
python scripts/v8_numbers.py"""
import json, os
from itertools import combinations
from math import comb
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); R = lambda f: os.path.join(ROOT, "results", f)
M = {}
f2 = lambda v: f"{v:.2f}"; f3 = lambda v: f"{v:.3f}"
L = [json.loads(l) for l in open(R("clustering_lottery.jsonl"))]
A = [np.array([f["ARI"] for f in r["fits"]]) for r in L]
def emax(a, k):
    x = np.sort(a); return sum(x[i] * comb(i, k - 1) for i in range(len(x))) / comb(len(x), k)
M["vzSdStarts"] = f2(np.mean([a.std(ddof=1) for a in A]))
M["vzTwoStart"] = f2(np.mean([np.mean([abs(x - y) for x, y in combinations(a, 2)]) for a in A]))
M["vzBestThreeAri"] = f2(np.mean([emax(a, 3) - a.mean() for a in A])); M["vzBestFiveAri"] = f2(np.mean([emax(a, 5) - a.mean() for a in A]))
# top five by ARI and NMI (matched clustering, mean over datasets of the per-dataset means in Supplementary Tables)
def read(f):
    out = {}
    for l in open(R(f)):
        p = [x.strip().rstrip("\\").strip() for x in l.split("&")]
        try: out[p[0]] = [float(x) for x in p[1:]]
        except ValueError: pass
    return out
Ta, Tn = read("supp/ari.tex"), read("supp/nmi.tex")
ma = {m: np.mean(v[1::2]) for m, v in Ta.items() if len(v) == 10}; mn = {m: np.mean(v[1::2]) for m, v in Tn.items() if len(v) == 10}
com = [m for m in ma if m in mn]; ra = sorted(com, key=lambda m: -ma[m]); rn = sorted(com, key=lambda m: -mn[m])
M["vzTopFiveSame"] = str(sum(ra[i] == rn[i] for i in range(5)))
F3 = json.load(open(R("v8_fig3_numbers.json")))
M["vzFigThreeHolm"] = str(sum(v["p_holm"] < 0.05 for v in F3.values()))
FS = json.load(open(R("v8_figS_numbers.json")))
M["vzBoundFrac"] = str(round(100 * FS["frac_boundary"]))
M["vzBoundP"] = f3(FS["acc_boundary"]["p_exact"]); M["vzBoundD"] = f"{FS['acc_boundary']['delta']:+.3f}".replace("-", "$-$")
M["vzInteriorP"] = f3(FS["acc_interior"]["p_exact"]); M["vzInteriorD"] = f"{FS['acc_interior']['delta']:+.3f}".replace("-", "$-$")
F2 = json.load(open(R("v8_fig2_numbers.json")))
M["vzMerfishNeg"] = str(F2["merfish_C_neg"]); M["vzMerfishN"] = str(F2["merfish_C_n"])
with open(R("paper_macros_v8.tex"), "w") as fh:
    fh.write("% manuscript V8 numbers (scripts/v8_numbers.py)\n")
    for k, v in M.items(): fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
    fh.write("\\renewcommand{\\vsGainNichepca}{0.000}\n")   # N-T4: no sign on a zero gain
print(M)
