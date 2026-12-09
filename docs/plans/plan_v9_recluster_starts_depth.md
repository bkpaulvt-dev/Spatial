# Plan: neutral reclustering (B1), spread of the 20-start protocol (B4a), depth thinning (B2)

Written 2026-12-09, before any of these three analyses was run, after the co-author's review of manuscript V8. Not registered
with a third party; like the other files in docs/plans/ it is a plan committed before the analysis, not a pre-registration.

## B1. Recluster every saved seed-0 embedding with three further clusterers

- **Embeddings.** The seed-0 embeddings of the 14 embedding methods on the 24 original sections (336 in all):
  - 273 regenerated with the unchanged runner (results/b1_runs);
  - 63 saved by the crossed-seed design (results/cs_runs, seed 0).
  - SEDR failed in its own R mclust call on all 24 sections (fix not approved), so **312** embeddings are expected. Missing ones are reported, not replaced.
  - Methods that return labels only (SpaGCN, BASS, BayesSpace) have no embedding and are not part of B1.
- **Common input for the new clusterers.** Each embedding dimension is z-scored, then reduced to the first min(20, d) principal components (sklearn PCA, random_state 0).
- **Clusterers.** K is the number of annotated domains, as in the benchmark.
  1. **k-means.** sklearn KMeans, K clusters, n_init 20, random_state 0.
  2. **Leiden to K.** A 15-nearest-neighbour graph (scanpy, random_state 0). The resolution is set by bisection on [0.005, 5] (up to 40 steps) to give exactly K clusters. If K cannot be reached, the closest partition is kept and k_found is recorded.
  3. **R mclust.** EEE, G = K, initialised on all observations (`initialization = list(subset = 1:n)`), so the fit is deterministic.
  4. **Reference A.** The benchmark's matched protocol: the tied 20-start Gaussian mixture on the raw embedding, i.e. the labels_matched already saved by the runner.
  5. **Reference B.** The same 20-start mixture on the z-scored 20 PCs, to separate the effect of the preprocessing from the effect of the clusterer.
- **Outcomes.**
  - ARI on annotated spots; NMI as a secondary metric.
  - Per clusterer: the equal-weight mean over the seven groups (three DLPFC donors, STARmap, MERFISH, breast cancer, Stereo-seq), and the rank of each method among the 13 with complete data.
  - Agreement between clusterers: Spearman correlation of the 13 group-level means, and per dataset whether the method order changes.
  - The rank of linear diffusion and of PCA under each clusterer.
  - The linear diffusion minus method difference per clusterer, with the same hierarchical bootstrap (5000 resamples, groups then sections).
- **Reproduction check.** Matched-protocol ARI of the regenerated embeddings against the archived seed-0 records (benchmark_runs.jsonl). The regenerated deep embeddings were trained on a different host, so exact equality is not expected; the differences are reported.
- **Interpretation, fixed in advance.** The claim "the clustering algorithm can reorder methods" is supported if the group-level order of the 13 methods changes between clusterers (any Spearman ρ < 1). It is supported **strongly** if:
  - the method ranked first changes, or
  - the rank of a method moves by 3 or more places.

## B4a. Spread of the 20-start protocol itself

- **Embeddings.** The 63 seed-0 embeddings of the crossed-seed design (9 methods × 7 sections; results/cs_runs).
- **Fits.** For each embedding, 200 single-start tied Gaussian mixtures (the settings of anisost.robust_gmm: reg_covar 1e-5; random_state 0–199). Record the ARI and mean log-likelihood of each fit.
- **Sets of 20.**
  - The 200 starts are cut into 10 disjoint sets of 20. In each set the fit with the highest likelihood is kept, as the 20-start protocol does.
  - Spread of the protocol = SD and range of these 10 ARIs.
  - As a check, 1000 random 20-subsets give a smoother SD.
- **Comparisons, on the same embeddings.**
  - single-start SD;
  - training-seed SD from the crossed design;
  - best of 200 by likelihood.
- **Outcome.** Mean protocol SD over the 63 embeddings, overall and per method. Every embedding with a protocol SD above 0.03 ARI is reported.

## B2. Depth thinning on breast cancer and Stereo-seq

- **Question.** Does the gain of linear diffusion over PCA grow when the counts per spot fall, with technology, panel and tissue held fixed?
- **Sections.**
  - breast cancer block_a_1 (median 20,761 counts per spot);
  - Stereo-seq E9.5_E1S1 (14,039);
  - Stereo-seq E10.5_E1S1 (11,786);
  - Stereo-seq E10.5_E2S1 (7,102).
- **Thinning.**
  - Each spot with total count above the target is thinned binomially (every count kept with probability target / total); spots at or below the target are unchanged.
  - Targets: 300, 1000 and 3000 counts per spot, plus the full data.
  - 3 thinning seeds per target (0, 1, 2); the full data are run once.
- **Methods.** linear diffusion and PCA through the unchanged adapters (ADAPTERS["linear_diffusion"], ADAPTERS["pca_gmm"], seed 0, same preprocessing), so the clustering is the 20-start mixture in both.
- **Outcome.** The linear diffusion minus PCA ARI at each depth, mean over the thinning seeds, per section.
- **Prediction (the counts-per-spot explanation in the Discussion).** The gain at 300 counts is larger than at full depth in all four sections. The explanation is **not supported** if:
  - the gain at 300 counts is no larger than at full depth in two or more of the four sections, or
  - the mean gain at 300 counts is below 0.05 ARI.
- **Limits.**
  - Stereo-seq labels come from clustering of the expression data, so thinning also weakens the signal that made the labels.
  - Thinning keeps the spot size and the tissue, but it is not a lower-depth experiment.

## Compute

- CPU only, two heavy slots on DeepMed2:
  - one slot runs R mclust;
  - the other runs the Python clusterers, then B4a, then B2.
- Scripts:
  - scripts/v9_b1_recluster.py
  - scripts/v9_b1_mclust.R
  - scripts/v9_b4a_starts.py
  - scripts/v9_b2_depth.py
  - driver: scripts/v9_run_all.sh
- Outputs go to results/v9_b1/, results/v9_b4a/ and results/v9_b2/.

## Amendment 1 (2026-12-09, after the co-author's V8 to-do PDF)

Written while B1 was running. For debugging, the analysis script had been run on the first 63 of 312 complete embeddings (STARmap
and part of DLPFC); the changes below follow the to-do and were not chosen from those partial numbers.

- **B1, k-means.** k-means with **50 starts** (random_state 0) is the primary k-means, as the to-do asks. The 20-start fit already
  run is kept and reported as a check.
- **B1, whole-brain MERFISH.** The seed-0 embeddings of the original methods on the three held-out Allen MERFISH sections
  (results/newdata_runs) are reclustered in the same way. These sections have 26,940 to 32,047 cells, so R mclust initialised on
  all observations would take hours per fit. There R mclust uses its default initialisation with `set.seed(1)` instead, and this
  is reported as a deviation. The whole-brain sections are analysed separately from the seven groups.
- **B4a.** The primary spread is the SD of the best-likelihood pick over **50 random sets of 20** of the 200 starts (rng seed 0),
  as the to-do asks; the 10 disjoint sets are kept as a check.
- **Added methods under matched clustering (to-do run 4, optional).** The runner already saved matched-clustering labels and
  metrics for CellCharter, MENDER, SpatialPCA, PRECAST and DR-SC on the 24 sections and on the whole-brain sections. So the same
  comparison as Figure 4B (linear diffusion minus method, hierarchical bootstrap over the seven groups, 5000 resamples) is made from
  these records, with no new runs. The hemisphere crop for GraphST and Spatial-MGCN on whole-brain sections is not run.
