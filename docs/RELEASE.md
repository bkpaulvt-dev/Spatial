# Release for reviewers (manuscript V7 = "SP-Ben-Main_v4"; V6 = "SP-Ben-Main_v3"; V5 = "SP-Ben-Main_v2"; V4 = "SP-Ben-Main_v1")

Everything needed to check or regenerate the results of the manuscript. Repository: github.com/bkpaulvt-dev/Spatial, branch `new-datasets`;
the release tag and Zenodo DOI are created by the authors at submission (placeholders in the manuscript until then).

## Data
- Dataset identifiers, URLs, repository commits of the annotation sources and label provenance: `configs/datasets.yaml` (24 original
  sections) and `configs/datasets_newdata.yaml` (Allen MERFISH, osmFISH, BaristaSeq, simulation). SHA-256 of every downloaded file:
  `data/CHECKSUMS.sha256`. Derived CSVs of third-party data are not redistributed; `scripts/newdata_allen.py --export` rebuilds them.
- Annotation provenance per label set: Supplementary Table S27 (`results/supp/v3_provenance.tex`).

## Code and environments
- Method commits and settings, and every deviation from the tutorials: `configs/methods.yaml` (original methods) and the header of each
  adapter or worker in `scripts/review_methods.py`, `scripts/review_workers/` and `scripts/review_*.R` (added methods).
- Python: `environment/requirements-lock.txt` (first machine) and `environment/requirements-lock-deepmed2.txt` (second server); method
  environments: `envs/*.freeze.txt` on the server (HiSTaR official, CellCharter/scVI, MENDER, Novae). R: `environment/R-packages.txt`,
  `environment/R-sessionInfo.txt`.
- Clean-environment check: `scripts/clean_env_check.sh` builds a fresh virtual environment from the lock file, runs linear diffusion and
  PCA on DLPFC 151673 and compares with the recorded ARI, and regenerates the V2 numbers and Figure 6 from the archived outputs; result:
  `results/clean_env_check.txt` (2026-11-28: ARI identical, 0 difference, for both methods; Figure 6 regenerated; of the three V2 tables,
  two were byte-identical and `v2_sdm.tex` listed two rows with missing values (PRECAST, SEDR) in the other order, because their order came
  from a Python set; the order is now fixed by name, V5). One pinned package, `louvain` 0.8.2 (used only by SpaGCN), did not build from
  source in the fresh environment.
- Extended check (V5): `scripts/clean_env_check_v5.sh` rebuilds the environment, runs the check above, then regenerates in it the
  cluster-aware statistics, every number file of the manuscript and Figures 2, 4 and 5 from the archived records and compares every tracked
  output with the committed version (text byte for byte, figures pixel by pixel at 150 dpi); result: `results/clean_env_check_v5.txt`
  (2026-12-02/05: ARI identical; all statistics, number and table files byte-identical except `results/mclust_perturbations_long.csv`, same
  rows in another order; Figures 5 and 6 pixel-identical; Figures 2 and 4 with identical text and numbers (pdftotext) and the same fonts,
  2-4% of pixels differing in glyph rendering; the PNG copies of the figures, including Supplementary Figure S1, are cropped to the text
  (bbox tight) and came out 1-6 pixels different in size, so they were not compared pixel by pixel. The regenerated copies of every differing
  file are in `results/clean_env_v5_diffs/` on the server; the committed files were kept).
- Figure 1 needs the cached sections and two embeddings (`results/cache`, `results/runs`, `results/emb`), large intermediates kept on the first
  machine. In V5 it was regenerated on the second server from inputs rebuilt there (annotation and coordinates from `spatialbench.data`, the
  seed-0 linear diffusion and HiSTaR embeddings from the crossed-seed runs, stored as float32): apart from the edited labels it matches the
  V4 figure except for a small shift of the 20 single-start dots in panel D (worst and best ARI unchanged, 0.23 and 0.67).

## Runs
- One JSON record per job with method, dataset, section, seed, host, threads, peak memory, run time, outcome and method version:
  `results/benchmark_runs*.jsonl` (first machine and big-memory reruns), `results/newdata_runs_deepmed2.jsonl`,
  `results/review_runs_deepmed2.jsonl`, `results/review_runs_d3d4_deepmed2.jsonl`, `results/cs_runs_deepmed2.jsonl`,
  `results/cavity_runs_deepmed2.jsonl`. Per-job predictions: `results/*_runs/<id>.npz`.
  Spatial-MGCN per-epoch ARI (V5): `results/mgcn_epochs/<dataset>__<section>.json`.
- Failures (host, threads, memory cap, peak memory, reason, attempts): `results/v3_failures.csv` (`scripts/v3_failure_table.py`).
  Retry rule: a job killed below 80% of the 30 GB cap is an infrastructure kill and is retried with unchanged settings; a job at the cap
  or the 24 h limit is final.

## Analyses specified before their results (commit and time of the specification; first job of the analysis)
These plans were written after the main results were known and were not registered with a third party; see `docs/plans/README.md`
(the plan files were renamed in V7 from their earlier review labels; content unchanged except the first line).

| Specification | Commit, time (EST) | First job |
|---|---|---|
| Simulation, `docs/plans/plan_simulation.md` | c9222cf, 2026-11-04 11:35 | pipeline start 2026-11-04 11:43 |
| Amendment 1 (reduced tier-3 design) | 89fa31c, 2026-11-04 12:00 | before any tier-3 job |
| Amendment 2 (slot use) | d2a2177, 2026-11-04 16:13 | cost only |
| Spatial-MGCN stopping rules, `docs/plans/plan_mgcn_stopping_rules.md` | e9b6f1e, 2026-11-04 19:07 | stage start 2026-11-09 22:28 |
| Equal-tuning arm, `docs/plans/plan_equal_tuning.md` | 4d288f4, 2026-11-20 00:38 | stage start 2026-11-22 12:11 |
| Crossed seeds, `docs/plans/plan_crossed_seeds.md` | 964eb10, 2026-11-28 11:23:09 | stage start 2026-11-28 11:23:19 |
| Cavity and boundary/size analyses, `docs/V3_REVISION_WORKPLAN.md` | 3715c70, 2026-11-28 11:24 | after the commit |

## Regenerating the manuscript numbers, tables and figures
```
make numbers supplement figures            # original analyses (paper_macros.tex, Figures 1-5, Tables S1-S23)
python scripts/paper_review_numbers.py     # V2 extensions: paper_macros_review.tex, Tables S24-S26
python scripts/make_fig_simulation_v2.py   # Figure 6
python scripts/v3_paired_effects.py        # V3: group-level paired effects, dataset weighting, DLPFC omission (Table S28)
python scripts/v3_small_tables.py          # V3: Table 1 both arms, Novae, Allen completion, HiSTaR pairs, boundary per donor
python scripts/cs_analysis.py              # V3: crossed seeds (after review_stage_cs.sh)
python scripts/v3_cavity.py                # V3: Cavity sensitivity (after review_stage_cavity.sh)
python scripts/v3_boundary_size.py         # V3: boundary distance and domain prevalence on real tissue
python scripts/v3_failure_table.py         # failure table
python scripts/v3_part2_numbers.py         # V3: macros for boundary/size, crossed seeds, Cavity (Tables S29-S31)
python scripts/mgcn_epoch_trace.py <ds> <section>   # V5: Spatial-MGCN per-epoch ARI (unchanged adapter), results/mgcn_epochs/
python scripts/v5_gmm_convergence.py       # V5: convergence of the Gaussian-mixture fits
python scripts/v5_numbers.py               # V5: BayesSpace square-lattice (Table S35), Spatial-MGCN epochs (Table S36, Figure S5), macros
bash scripts/clean_env_check_v5.sh         # V5: clean-environment regeneration check
python scripts/v6_boundary_physical.py      # V6: boundary distance (um) and domain area (mm2) on Visium, MERFISH, Stereo-seq (Table S37)
python scripts/v6_numbers.py               # V6: macros
python scripts/v7_exact_tests.py           # V7: exact group-level sign-flip tests, Holm, power, equivalence groups
STATS_EXCLUDE=starmap,merfish,stereo python scripts/stats_cluster_aware.py   # V7: analysis without method-drawn / clustering-derived labels
python scripts/v7_numbers.py               # V7: macros (paper_macros_v7.tex) and tables v7_*.tex (crossed seeds, protocol change, paired effects, analysis without method-drawn labels, Cavity); v7_provenance.tex and v7_failures_summary.tex are written by hand from the sources and v3 failure counts
python scripts/make_fig_allen_maps_v7.py   # V7: Allen MERFISH maps (Figure 6B) and misassignment maps (Supplementary Figure S5)
python scripts/v7_renumber_supp.py         # V7: supplementary items numbered by first citation (rewrites paper/supp_labels_v7.tex)
sh scripts/package_overleaf_v7.sh          # V7: Overleaf bundle in deliverables/overleaf_V7
cd paper && tectonic main.tex && tectonic supplementary.tex
```
