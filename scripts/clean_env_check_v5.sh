#!/bin/bash
# Revision V5 (plan item 4: "run a small benchmark from a clean environment and regenerate the figures from the archived outputs").
# 1) scripts/clean_env_check.sh: rebuilds the fresh venv from environment/requirements-lock-deepmed2.txt, reruns linear diffusion and PCA on
#    DLPFC 151673 and compares the ARI, reruns the V2 numbers and Figure 6.
# 2) In that venv, regenerates from the archived per-run records: the cluster-aware statistics (stats_cluster_aware.py, four variants of
#    `make stats`), the original numbers (paper_numbers.py, paper_v2.py, coverage_matrix.py), the V3/V4 numbers (v3_paired_effects.py,
#    v3_small_tables.py, v3_part2_numbers.py), and Figures 2 (accuracy), 4 (clustering variability) and 5 (protocol, V3 panel F).
#    brca_coarse.py is not rerun: it needs the breast cancer embeddings in results/emb, a large intermediate kept on the first machine.
# 3) Every tracked output is compared with the committed version (git): text files byte for byte, figures pixel by pixel after rendering
#    both PDFs at 150 dpi (PDF bytes differ by creation date). A differing file is copied to results/clean_env_v5_diffs/ and the committed
#    version restored. Log: results/clean_env_check_v5.txt
set -e
BASE=/mnt/disk/bikashkumar/SpatialBench; cd "$BASE/Spatial"
bash scripts/clean_env_check.sh >/dev/null
. "$BASE/Spatial/scripts/deepmed2_env.sh"
V="$BASE/envs/clean_check"; OUT=results/clean_env_check_v5.txt; T=$(mktemp -d -p "$BASE/tmp"); DIFFS=results/clean_env_v5_diffs
export PYTHONPATH="$PWD:$PWD/scripts" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
run() { "$V/bin/python" -W ignore "$@" >"$T/last.log" 2>&1 && echo "ran: $*" || { echo "FAILED: $* ($(tail -1 "$T/last.log"))"; }; }
{ echo "clean-environment check V5, $(date '+%F %T'), venv $V rebuilt from the lock by scripts/clean_env_check.sh ($("$V/bin/python" -V 2>&1))"
  echo "--- part 1 (scripts/clean_env_check.sh):"; cat results/clean_env_check.txt
  echo "--- part 2: regeneration from archived records"
  run scripts/stats_cluster_aware.py
  STATS_SOURCE=runner run scripts/stats_cluster_aware.py
  STATS_EXCLUDE=starmap,stereo run scripts/stats_cluster_aware.py
  STATS_EXCLUDE=brca,stereo run scripts/stats_cluster_aware.py
  run scripts/paper_numbers.py
  run scripts/paper_v2.py
  run scripts/coverage_matrix.py
  run scripts/paper_review_numbers.py
  run scripts/v3_paired_effects.py
  run scripts/v3_small_tables.py
  run scripts/v3_part2_numbers.py
  run scripts/make_figures_nar.py accuracy robustness
  FIG_V3=1 run scripts/make_figures_nar.py protocol
  echo "--- part 3: comparison with the committed files"
  mkdir -p "$DIFFS"; nsame=0; ndiff=0
  for f in $(git diff --name-only -- results docs/figures); do
    case "$f" in
      *.pdf)
        git show "HEAD:$f" > "$T/committed.pdf"
        pdftoppm -r 150 -png "$T/committed.pdf" "$T/c" ; pdftoppm -r 150 -png "$f" "$T/n"
        same=$("$V/bin/python" - "$T" <<'PY'
import glob, sys, numpy as np
from PIL import Image
c = sorted(glob.glob(sys.argv[1] + "/c*.png")); n = sorted(glob.glob(sys.argv[1] + "/n*.png"))
ok = len(c) == len(n) and all(np.array_equal(np.asarray(Image.open(a)), np.asarray(Image.open(b))) for a, b in zip(c, n))
frac = 0.0 if ok or len(c) != len(n) else max(float((np.asarray(Image.open(a)) != np.asarray(Image.open(b))).any(-1).mean()) for a, b in zip(c, n))
print("identical" if ok else f"DIFFERENT ({frac:.4%} of pixels)")
PY
)
        rm -f "$T"/c*.png "$T"/n*.png
        echo "$f: rendered pages $same (PDF bytes differ only if metadata differs)"
        if [ "$same" = identical ]; then nsame=$((nsame+1)); git checkout -q -- "$f"; else ndiff=$((ndiff+1)); cp "$f" "$DIFFS/"; git checkout -q -- "$f"; fi ;;
      *)
        echo "$f: DIFFERS (text)"; git diff --stat -- "$f" | head -1; cp "$f" "$DIFFS/$(basename "$f")"; git checkout -q -- "$f"; ndiff=$((ndiff+1)) ;;
    esac
  done
  ntracked=$(git ls-files results docs/figures | wc -l)
  echo "summary: $nsame figure(s) regenerated pixel-identical with new PDF metadata; $ndiff file(s) different (copies in $DIFFS); every other tracked file under results/ and docs/figures/ unchanged ($ntracked tracked files)"
} | tee "$OUT"
rmdir "$DIFFS" 2>/dev/null || true
