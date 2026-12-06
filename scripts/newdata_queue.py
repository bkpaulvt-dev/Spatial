"""Resumable queue for the new-datasets extension (docs/plans/plan_added_data_and_methods.md section 3; docs/plans/plan_simulation.md).

Reuses the standardised runner of bench_queue.py (run() -> bench_run.py under resource measurement) without touching it, but
reads configs/datasets_newdata.yaml (the original registry must not change) and writes only new files:
  results/newdata_runs_<host>.jsonl      one record per run (newest per id wins), tagged host / extension
  results/newdata_runs/<id>.json|npz     per-job files (git-ignored like results/runs)
Methods are queued cheapest first (median wall seconds per observation in the original benchmark); all sections of one method before
the next method. Errors: out-of-memory / timeout are final (recorded, not retried); other errors are retried up to --max-attempts with
unchanged settings. Nothing about any method is changed.

  python scripts/newdata_queue.py --dry-run [--datasets sim_bands] [--max-methods N]
Tier-3 methods (TIER3) run only seed 0 / replicate 0 on the simulation (amendment of the pre-registration); real datasets: all methods x 3 seeds.
  python scripts/newdata_queue.py --datasets sim_bands sim_blocks --workers 2
"""
import argparse, json, os, socket, statistics, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, ".."))
# one-thread rule on the shared server: pools that ignore OMP_NUM_THREADS (numba, numexpr) are limited here, and scripts/thread_shim/sitecustomize.py (PYTHONPATH) applies a threadpoolctl limit of 1 in every job process
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
os.environ["PYTHONPATH"] = os.path.join(os.path.dirname(os.path.abspath(__file__)), "thread_shim") + os.pathsep + os.environ.get("PYTHONPATH", "")
sys.path[:0] = [ROOT, HERE]
import yaml  # noqa: E402
import bench_queue as bq  # noqa: E402
from adapters import ADAPTERS, SERIAL, VISIUM_ONLY  # noqa: E402
from bench_run import job_id  # noqa: E402
from spatialbench.data import VISIUM  # noqa: E402

HOST = socket.gethostname().lower()
BASE = os.environ.get("BASE", "/mnt/disk/bikashkumar/SpatialBench")
HOLD = os.path.join(BASE, "newdata_hold")      # while this file exists the queue waits before starting (lets the real-data phase go first)
# Amendment of docs/plans/plan_simulation.md (2026-11-04, based only on cost): the 8 tier-3 (deep) methods run a REDUCED design on the
# simulation: seed 0, replicate 0 of every setting (9 tissues per method). Tiers 1 and 2 keep the full design (45 tissues x 3 seeds).
# Amendment 2 of docs/plans/plan_simulation.md (2026-11-04, cost only): this queue uses ONE heavy slot (worker cap from $BASE/newdata_workers, default 1; the review stages use the
# other slot), and the sim_ tier-3 methods wait until the review runner has finished (PIPELINE_DONE or STOP in review_status.txt).
REVIEW_STATUS = os.path.join(BASE, "review_status.txt")
def worker_cap(w):
    try: return max(1, min(w, int(open(os.path.join(BASE, "newdata_workers")).read().split()[0])))
    except Exception: return min(w, 1)
def review_finished():
    try: t = open(REVIEW_STATUS).read(); return "PIPELINE_DONE" in t or "STOP:" in t
    except Exception: return False

# A job killed while its own memory was small was killed by the machine-wide guard (spatialbench/resources.py kills when < 0.8 GB of the shared machine's RAM is left) or by the kernel because OTHER users
# used the RAM: that is an infrastructure failure, not a "memory limit" of the method. Only a job that reached 80% of the per-job cap is a real memory limit (final); the others are retried with unchanged settings.
CAP_GB = float(os.environ.get("SPATIALBENCH_MAX_RSS_GB", "30") or 30)
def real_oom(res):
    return bool(res.get("oom_killed")) and float(res.get("peak_rss_gb") or 0) >= 0.8 * CAP_GB
def wait_ram(min_gb=25):
    """Do not start a job while the shared machine has less than min_gb of RAM available (the owner's rule: pause under 25 GB)."""
    import psutil, time
    while psutil.virtual_memory().available < min_gb * 2 ** 30:
        time.sleep(60)
TIER3 = ("bass", "deepst", "spaceflow", "stagate", "graphst", "spatial_mgcn", "bayesspace", "ccst")
REG = os.path.join(ROOT, "configs", "datasets_newdata.yaml")
RUNS = os.path.join(ROOT, "results", "newdata_runs")
ORIG = os.path.join(ROOT, "results", "benchmark_runs.jsonl")


def run_guarded(j, timeout, threads):
    wait_ram()
    return bq.run(j, timeout, threads)


def method_cost():
    """Median wall seconds per observation per method in the original benchmark (cheap first); unknown methods last."""
    c = {}
    if os.path.exists(ORIG):
        for r in map(json.loads, open(ORIG)):
            res = r.get("resources") or {}
            if r.get("status") == "ok" and not r.get("host") and r.get("n_obs") and "wall_s" in res:
                c.setdefault(r["method"], []).append(res["wall_s"] / r["n_obs"])
    return {m: statistics.median(v) for m, v in c.items()}


def final_error(r):
    res = r.get("resources") or {}
    return r.get("status") != "ok" and (real_oom(res) or res.get("timed_out"))


def has_data(ds, sec):
    if ds.startswith("sim_"):
        return os.path.exists(os.path.join(ROOT, "data", "Sim", ds, f"{sec}.h5ad"))
    return os.path.exists(os.path.join(ROOT, "data", "ext", "csv", f"{ds}_{sec}_counts.csv"))     # targeted panels via the CSV fallback


def build(datasets, sections, seeds, methods, out, max_attempts, require_data=True):
    reg = yaml.safe_load(open(REG))["datasets"]
    done, attempts = set(), {}
    if os.path.exists(out):
        for r in map(json.loads, open(out)):
            attempts[r["id"]] = attempts.get(r["id"], 0) + 1
            if r["status"] == "ok" or final_error(r) or attempts[r["id"]] >= max_attempts:
                done.add(r["id"])
            else:
                done.discard(r["id"])
    cost = method_cost()
    order = sorted(methods, key=lambda m: (cost.get(m, 1e9), m))
    secs = [(ds, sec) for ds, card in reg.items() for sec in card["sections"]
            if (not datasets or ds in datasets) and (not sections or sec in sections)]
    plan = []
    for m in order:
        jobs = [(ds, sec, m, s) for ds, sec in secs for s in seeds
                if not (m in VISIUM_ONLY and ds not in VISIUM) and job_id(ds, sec, m, s) not in done
                and (not require_data or has_data(ds, sec))
                and not (m in TIER3 and ds.startswith("sim_") and (s != 0 or not sec.endswith("_r0")))]   # reduced design for tier 3
        plan.append((m, jobs))
    return plan, cost


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datasets", nargs="+"); ap.add_argument("--sections", nargs="+")
    ap.add_argument("--methods", nargs="+", default=sorted(ADAPTERS)); ap.add_argument("--seeds", nargs="+", type=int, default=[0, 1, 2])
    ap.add_argument("--workers", type=int, default=2, help="parallel jobs (rule: at most 2 heavy jobs); serial methods run alone")
    ap.add_argument("--timeout", type=int, default=24 * 3600); ap.add_argument("--max-attempts", type=int, default=3)
    ap.add_argument("--max-methods", type=int, help="only the N cheapest methods (tiering)")
    ap.add_argument("--no-require-data", action="store_true"); ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--ignore-hold", action="store_true", help="run although the hold file exists (used by the real-data phase itself)")
    ap.add_argument("--out", default=os.path.join(ROOT, "results", f"newdata_runs_{HOST}.jsonl"))
    a = ap.parse_args()
    plan, cost = build(a.datasets, a.sections, a.seeds, a.methods, a.out, a.max_attempts, not a.no_require_data)
    if a.max_methods:
        plan = plan[:a.max_methods]
    n_obs = 14400
    tot = 0.0
    for m, jobs in plan:
        est = cost.get(m, float("nan")) * n_obs / 3600
        tot += est * len(jobs) / (1 if m in SERIAL else a.workers)
        print(f"  {m:<17s} {len(jobs):4d} jobs  ~{est:5.2f} h each (linear scaling to 14,400 obs; superlinear methods take longer)", flush=True)
    print(f"{sum(len(j) for _, j in plan)} jobs; rough lower bound {tot:.0f} h with {a.workers} workers", flush=True)
    if a.dry_run:
        return
    os.makedirs(RUNS, exist_ok=True); bq.RUNS = RUNS      # bq.run() reads this module global: keep the new per-job files apart
    if os.path.exists(HOLD) and not a.ignore_hold:
        print(f"hold file {HOLD} present: waiting (real-data phase first)", flush=True)
        while os.path.exists(HOLD):
            time.sleep(300)
    a.workers = worker_cap(a.workers)
    for m, jobs in plan:
        if not jobs:
            continue
        if m in TIER3 and jobs[0][0].startswith("sim_") and not review_finished():
            print(f"tier-3 simulation methods paused until the review runner has finished (Amendment 2); waiting before {m}", flush=True)
            while not review_finished():
                time.sleep(600)
        with ThreadPoolExecutor(1 if m in SERIAL else a.workers) as ex:
            futs = [ex.submit(run_guarded, j, a.timeout, 1) for j in jobs]
            for fut in as_completed(futs):
                r = fut.result(); r["host"] = HOST; r["extension"] = "newdata"
                res = r.get("resources") or {}
                r["outcome"] = "ok" if r["status"] == "ok" else "time limit" if res.get("timed_out") else "memory limit" if real_oom(res) else "error"
                if res.get("oom_killed") and not real_oom(res): r["infra_kill"] = True   # killed by machine-wide memory exhaustion (other users), retried
                r["design"] = "reduced" if (r["method"] in TIER3 and r["dataset"].startswith("sim_")) else "full"
                with open(a.out, "a") as f:
                    f.write(json.dumps(r) + "\n")
                met = r.get("metrics", {})
                print(f"{r['id']:<48} {r['status']:<5} ARI={met.get('ARI', float('nan')):.3f} t={r['resources']['wall_s']:.0f}s "
                      f"mem={r['resources']['peak_rss_gb']:.1f}GB", flush=True)
    print("NEWDATA_QUEUE_DONE", flush=True)


if __name__ == "__main__":
    main()
