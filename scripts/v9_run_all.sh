#!/bin/bash
# V9 CPU analyses (docs/plans/plan_v9_recluster_starts_depth.md). Two heavy slots: R mclust in one, the Python steps in the other.
#   setsid nohup bash scripts/v9_run_all.sh > results/v9_run_all.log 2>&1 &
. "$(dirname "$0")/deepmed2_env.sh"; . "$(dirname "$0")/spatialbench_path.sh"
cd "$BASE/Spatial" || exit 1
disk_guard 2>/dev/null || true
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
python -W ignore scripts/v9_b1_recluster.py --prep || exit 1
( OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript scripts/v9_b1_mclust.R results/v9_b1/csv results/v9_b1/mclust > results/v9_b1/mclust.log 2>&1 ) &
RPID=$!
python -W ignore scripts/v9_b1_recluster.py --cluster > results/v9_b1/python.log 2>&1; echo B1_PYTHON_DONE
python -W ignore scripts/v9_b4a_starts.py > results/v9_b4a.log 2>&1; echo B4A_DONE
python -W ignore scripts/v9_b2_depth.py > results/v9_b2.log 2>&1; echo B2_DONE
wait $RPID; python -W ignore scripts/v9_b1_recluster.py --collect; echo V9_ALL_DONE
