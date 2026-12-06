"""Manuscript V8: save the bootstrap draws behind Figure 4B (half-eye plots) and 4C (rank-probability heat map).
Runs scripts/stats_cluster_aware.py unchanged in logic (same data, same seed 0, same order of random draws), with three hooks added
in memory: keep the 5000 draws of every comparison, keep the 5000 x methods rank matrix of each ranking, and write the summary to
results/v8_stats_check.json instead of overwriting results/stats_cluster_aware.json. Then checks that every interval, P(best)
and rank interval equals the published file, and writes results/v8_boot_draws.npz.
python scripts/v8_boot_draws.py"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..")
src = open(os.path.join(HERE, "stats_cluster_aware.py")).read()
hooks = [("        draws, point = hboot(delta, SEC)\n", "        draws, point = hboot(delta, SEC)\n        DRAWS[f'{proto}/{m}'] = draws.copy()\n"),
         ("  return {LABEL.get(m, \"Linear diffusion\"): {\"p_best\"", "  RANKS.append(([LABEL.get(m, 'Linear diffusion') for m in names], ranks.copy()))\n  return {LABEL.get(m, \"Linear diffusion\"): {\"p_best\""),
         ("json.dump(out, open(R(OUTF), \"w\"), indent=1)", "json.dump(out, open(R('v8_stats_check.json'), 'w'), indent=1)")]
for a, b in hooks:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
g = {"__name__": "__main__", "__file__": os.path.join(HERE, "stats_cluster_aware.py"), "DRAWS": {}, "RANKS": []}
sys.argv = ["stats_cluster_aware.py"]
exec(compile(src, "stats_cluster_aware.py", "exec"), g)
new = json.load(open(os.path.join(ROOT, "results", "v8_stats_check.json"))); old = json.load(open(os.path.join(ROOT, "results", "stats_cluster_aware.json")))
assert new["comparisons"] == old["comparisons"], "comparisons differ"
for k in ("ranking", "ranking_own", "ranking_complete", "means_standard", "means_robust"):
    assert new[k] == old[k], k
print("identical to results/stats_cluster_aware.json")
names, ranks = g["RANKS"][0]          # first call = primary ranking, matched clustering
np.savez_compressed(os.path.join(ROOT, "results", "v8_boot_draws.npz"), rank_names=np.array(names), ranks=ranks,
                    **{"d__" + k.replace("/", "__"): v for k, v in g["DRAWS"].items()})
os.remove(os.path.join(ROOT, "results", "v8_stats_check.json"))
print("wrote results/v8_boot_draws.npz", len(g["DRAWS"]), "comparisons;", ranks.shape)
