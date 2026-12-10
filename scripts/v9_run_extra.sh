#!/bin/bash
# V9 plan amendment 1: k-means 50 starts and whole-brain reclustering. Waits for scripts/v9_run_all.sh to free each slot.
#   setsid nohup bash scripts/v9_run_extra.sh > results/v9_run_extra.log 2>&1 &
. "$(dirname "$0")/deepmed2_env.sh"; . "$(dirname "$0")/spatialbench_path.sh"
cd "$BASE/Spatial" || exit 1
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
( until grep -q "MCLUST_DONE" results/v9_b1/mclust.log 2>/dev/null && [ -f results/v9_b1/csv_wb/READY ]; do sleep 60; done
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript scripts/v9_b1_mclust.R results/v9_b1/csv_wb results/v9_b1/mclust_wb default > results/v9_b1/mclust_wb.log 2>&1 ) &
RPID=$!
until grep -q "B2_DONE" results/v9_run_all.log 2>/dev/null; do sleep 60; done
python -W ignore scripts/v9_b1_extra.py --wb-prep; echo WB_PREP_DONE
python -W ignore scripts/v9_b1_extra.py --kmeans50 > results/v9_b1/kmeans50.log 2>&1; echo KMEANS50_DONE
python -W ignore scripts/v9_b1_extra.py --wb-cluster > results/v9_b1/wb_python.log 2>&1; echo WB_PYTHON_DONE
wait $RPID; python -W ignore scripts/v9_b1_extra.py --wb-collect; echo V9_EXTRA_DONE
