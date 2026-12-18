#!/bin/bash
# Clean-environment check behind the statement in Data availability: every number file the manuscript reads and the figures drawn from records.
# 1) scripts/clean_env_check.sh: rebuilds the fresh venv $BASE/envs/clean_check from environment/requirements-lock-deepmed2.txt, reruns
#    linear diffusion and PCA on DLPFC 151673 seed 0 and compares the ARI with the recorded runs.
# 2) In that venv, regenerates from the archived per-run records: the statistics, every macro file that main.tex and supplementary.tex read
#    (paper_macros*.tex), the supplementary tables (make_supplement.py, v9_source_tables.py, v10_analysis.py, variation_analysis.py,
#    marker_analysis.py summary, variation_macros.py, fig_recluster.py, v6_boundary_physical.py, v9_analysis.py) and the figures drawn from records: main Figures 2 to 6 and Supplementary Figures
#    S1, S2, S4, S5, S7 and S8. Not regenerated: Figure 1, Figure 7 and Supplementary Figures S3 and S6 (domain maps coloured from stored
#    renderings), three hand-compiled tables (label provenance, failure summary, comparison with earlier benchmarks), the lme4 check (R)
#    and the marker-gene refits (R; their labels are archived and checked by marker_analysis.py check).
#    make_supplement.py also rewrites paper/supplementary.tex and paper/supp_labels.tex, which are maintained by hand since V7: both are
#    restored from git afterwards (only its results/supp tables are compared).
# 3) Every tracked output under results/ and docs/figures/ is compared with the committed version (HEAD): text byte for byte, figures pixel
#    by pixel after rendering both PDFs at 150 dpi. A differing file is copied to results/clean_env_diffs/ and the committed version is
#    restored. Log: results/clean_env_check_all.txt. SKIP_SLOW=<commit of an earlier full check> leaves out v6_boundary_physical.py (2.6 h)
#    if neither the script nor its committed outputs changed since that commit; the log then says so.     bash scripts/clean_env_check_all.sh   (commit first: the comparison is with HEAD)
set -e
BASE=/mnt/disk/bikashkumar/SpatialBench; cd "$BASE/Spatial"
[ -z "$(git status --porcelain -- results docs/figures paper/supplementary.tex paper/supp_labels.tex | grep -v '^??')" ] || { echo "commit or stash tracked changes under results/, docs/figures/ and the supplement first"; exit 1; }
bash scripts/clean_env_check.sh >/dev/null
. "$BASE/Spatial/scripts/deepmed2_env.sh"
V="$BASE/envs/clean_check"; OUT=results/clean_env_check_all.txt; T=$(mktemp -d -p "$BASE/tmp"); DIFFS=results/clean_env_diffs
export PYTHONPATH="$PWD:$PWD/scripts" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
run() { local t0=$SECONDS; if "$V/bin/python" -W ignore "$@" >"$T/last.log" 2>&1; then echo "ran: $* ($((SECONDS - t0)) s)"; else echo "FAILED: $* ($(tail -1 "$T/last.log"))"; fi; }
{ echo "clean-environment check, $(date '+%F %T'), commit $(git rev-parse --short HEAD), venv $V rebuilt from the lock by scripts/clean_env_check.sh ($("$V/bin/python" -V 2>&1))"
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
  run scripts/v5_numbers.py
  run scripts/v6_numbers.py
  run scripts/v7_numbers.py
  run scripts/v8_numbers.py
  run scripts/v9_numbers.py
  run scripts/v9_source_tables.py
  if [ -n "$SKIP_SLOW" ] && git diff --quiet "$SKIP_SLOW" HEAD -- scripts/v6_boundary_physical.py results/v6_boundary_physical.csv results/v6_boundary_physical.json results/supp/v6_bound_physical.tex configs environment/requirements-lock-deepmed2.txt; then
    echo "not rerun: scripts/v6_boundary_physical.py (2.6 h; script, table and package lock unchanged since the full check of commit $SKIP_SLOW)"
  else run scripts/v6_boundary_physical.py; fi
  run scripts/v9_analysis.py
  run scripts/v10_analysis.py
  cp paper/supplementary.tex "$T/supplementary.tex.keep"
  run scripts/make_supplement.py
  git checkout -q -- paper/supplementary.tex paper/supp_labels.tex
  cmp -s paper/supplementary.tex "$T/supplementary.tex.keep" && echo "paper/supplementary.tex and paper/supp_labels.tex restored from git after make_supplement.py"
  run scripts/variation_analysis.py
  run scripts/marker_analysis.py check
  run scripts/marker_analysis.py summary
  run scripts/variation_macros.py
  run scripts/fig_robust.py
  run scripts/fig_variation.py
  run scripts/fig_recluster.py
  run scripts/fig_protocol.py
  run scripts/fig_accuracy.py
  run scripts/figS_simulation.py
  run scripts/figS_sensitivity_starts_boundary.py
  run scripts/figS_mgcn.py
  run scripts/figS_depth.py
  run scripts/alt_text.py
  echo "--- part 3: comparison with the committed files"
  mkdir -p "$DIFFS"; nsame=0; ndiff=0
  for f in $(git diff --name-only -- results docs/figures); do
    case "$f" in
      results/clean_env_check.txt|results/clean_env_check_all.txt) continue ;;   # the logs of this check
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
        echo "$f: rendered pages $same"
        if [ "$same" = identical ]; then nsame=$((nsame+1)); else ndiff=$((ndiff+1)); cp "$f" "$DIFFS/"; fi
        git checkout -q -- "$f" ;;
      *)
        echo "$f: DIFFERS (text)"; git diff --stat -- "$f" | head -1; cp "$f" "$DIFFS/$(basename "$f")"; git checkout -q -- "$f"; ndiff=$((ndiff+1)) ;;
    esac
  done
  ntracked=$(git ls-files results docs/figures | wc -l)
  echo "summary: $nsame figure(s) regenerated pixel-identical (new PDF metadata only); $ndiff file(s) different (copies in $DIFFS); every other tracked file under results/ and docs/figures/ unchanged ($ntracked tracked files)"
} | tee "$OUT"
rmdir "$DIFFS" 2>/dev/null || true
rm -rf "$T"
