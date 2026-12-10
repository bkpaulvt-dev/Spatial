#!/bin/bash
# V10 re-clustering of the unscaled embeddings (docs/plans/plan_v10_unscaled_recluster.md). Two heavy slots:
#   slot 1: R mclust worker A from the start;
#   slot 2: SEDR embeddings, Python clusterers, then R mclust worker B.
#   setsid nohup bash scripts/v10_run_all.sh > results/v10_run_all.log 2>&1 &
. "$(dirname "$0")/deepmed2_env.sh"; . "$(dirname "$0")/spatialbench_path.sh"
cd "$BASE/Spatial" || exit 1
disk_guard 2>/dev/null || true
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
O=results/v10_recluster; mkdir -p $O
python -W ignore scripts/v10_recluster.py --prep || exit 1; echo PREP_DONE
r_worker() {   # $1 = worker name: the three CSV folders in turn
  for arm in "csv_raw mclust_raw full" "csv_z_sedr mclust_z_sedr full" "csv_wb_raw mclust_wb_raw default"; do
    set -- $arm "$1"
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 Rscript scripts/v10_mclust.R $O/$1 $O/$2 $3 $4 >> $O/mclust_$4.log 2>&1
    set -- "$4"
  done
  echo "R_WORKER_DONE $1"
}
r_worker A &
RA=$!
python -W ignore scripts/v10_sedr_embed.py > $O/sedr_embed.log 2>&1; echo SEDR_EMBED_DONE
python -W ignore scripts/v10_recluster.py --prep-sedr; echo PREP_SEDR_DONE
python -W ignore scripts/v10_recluster.py --cluster > $O/python.log 2>&1; echo PYTHON_DONE
r_worker B
wait $RA
python -W ignore scripts/v10_recluster.py --collect; echo V10_ALL_DONE
