# Response tracker for SP-Ben_V1_Revision_Plan.md (reviewed draft "v0" = manuscript V2; revision = V6, exported as SP-Ben-Main_v3.pdf)

V5 closes the items that an audit of V4 against the plan found only partly done (marked **V5**); V6 adds the physical-unit version of the real-tissue analysis (marked **V6**). Section and table numbers refer to V6.

Status per plan item: **evidence** (resolved by a new analysis or experiment), **narrowed** (resolved by limiting the claim), **open**
(stated as a limitation). Every number is a script-generated macro.

## 1. Main claim and ranking analysis
| Item | Result | Where | Resolution |
|---|---|---|---|
| Lead with the fixed-embedding experiment | Abstract and Discussion open with the mean within-embedding range 0.16 (336 embeddings, 20 single starts) and the largest range 0.60 | Abstract; Discussion para 1 | evidence (existing) + rewrite |
| Linear diffusion exploratory | 8/16 unadjusted, 3 Bonferroni, none equivalent within +-0.03; post hoc reference stated | Abstract; Results 1 | narrowed |
| Recompute Figure 2 sensitivity analyses | Group-weighted 8/16 favour diffusion; dataset-weighted 4/16; without DLPFC 2 favour diffusion, 1 (BASS, -0.058) favours the comparator; per-donor/study effects; joint resampling per pair; BayesSpace own denominator (single group without DLPFC, no interval); rank frequencies conditional | Results 1; Table S28 | evidence |
| Section-level tests (Figure 5F, boundary) | Figure 5F: group-level effect with 95% interval (only GraphST excludes 0); AnisoST boundary per donor +0.031, +0.026, +0.017 (descriptive) | Figure 5F; Results 2 | evidence |
| Extension and tuning claims | Five complete added-method comparisons; Novae separate (19 sections, 6 groups, paired); Table 1 untuned vs tuned on the same 18 test sections and seeds; study sharing of dev/test sections noted; tuning conclusion limited to training-free methods | Results (extensions); Table 1 | evidence + narrowed |

## 2. Crossed seeds and clustering assumptions
| Item | Result | Where | Resolution |
|---|---|---|---|
| Freeze subset before results | docs/PREREGISTERED_CROSSED_SEED.md, commit 964eb10, 10 s before the first job | Methods; RELEASE.md | evidence |
| Cross 5 training seeds x 20 clustering starts | 315/315 runs; repeated seeds reproduce the benchmark (189/189 identical); GMM within-embedding SD 0.045 vs between-seed SD 0.013 (corrected); within larger for all 9 methods; learned methods 0.039 vs 0.023; closest for SpaceFlow and HiSTaR | Results "Clustering starts varied more than training seeds"; Table S29 | evidence |
| Restart count; second clusterer | **V5:** every Gaussian mixture documented (scikit-learn 1.9.1; embedding as output, no rescaling; dimension per method 20-64; tied covariance; 1e-5 covariance regularisation; k-means initialisation per start; tol 1e-3, max 100 EM iterations); all 1,260 single-start and 63 20-start fits on the crossed-seed seed-0 embeddings converged (median 17, max 53 iterations). Best-likelihood at 1/3/20 starts: 0.439/0.449/0.450; k-means restart variation persists (range 0.07-0.16 per dataset) but method order changes on DLPFC, breast and Stereo-seq (rho 0.31, 0.43, 0.12; STARmap 0.87, MERFISH 0.80); benchmark-assigned GMM for HiSTaR/BANKSY and internal clustering of BASS/SpaGCN/BayesSpace labelled | Results; Methods; Figure 5 caption | evidence |
| Known K | **V5:** Figure 1 drawing now states it (panel B: annotated number of domains K given to every method; panel E: labels used only for scoring); Figure 1 caption and Methods: K supplied, labels only for scoring and specified dev/oracle analyses; BIC sweep described as sensitivity centred on annotated K (329/336 upper endpoint; diffusion third); conclusions scoped to known K | Figure 1; Results; Limitations | narrowed |

## 3. Biological interpretation
| Item | Result | Where | Resolution |
|---|---|---|---|
| Annotation provenance; breast endpoints | Provenance table for all 8 label sets; breast 20-region (0.545) and 4-class (0.19) reported together with the mapping | Table S27; Results 2 | evidence |
| Cavity sensitivity (scoring only) | 45 predictions (SEDR failed); excluding Cavity raises ARI by 0.041 on average; order changes (rho 0.74); diffusion 0.297 -> 0.347 but rank 11 -> 14 of 15. Graph-exclusion rerun not done (not claimed) | Results 2; Table S30; Limitations | evidence |
| Real-tissue boundary / domain size; representative map | **V6:** physical units where the coordinate unit is documented (Visium 100 um, Stereo-seq bin50 25 um, MERFISH um; STARmap excluded, unit undocumented; Table S37): gain over PCA +0.042 within 100 um of a boundary rising to +0.212 beyond 500 um; by domain area the gain was largest for the smallest domains in all 5 groups with more than one size class (+0.325 below 0.1 mm2 to +0.018 above 2 mm2), negative for the largest domains of breast cancer and Stereo-seq; Results and Discussion wording on 'large domains' corrected; 6-NN radius 101 um Visium, 32 um MERFISH, 35 um Stereo-seq. Diffusion minus PCA accuracy +0.016 at boundaries rising to +0.170 beyond 8 spacings; near zero in breast and Stereo-seq; no consistent prevalence pattern; Visium 6-NN radius about 101 um; Allen example (Figure 3C/D, fixed rule) | Results 2; Table S31; Figure 3 | evidence |
| Bound the tissue comparison | Five of seven groups brain, one breast section, Allen one mouse; Allen 0.420, rank 5 among 14 with all three sections; completion by method and seed; composition explanation labelled a hypothesis; dataset-specific wording | Results; Discussion; Table S33 | narrowed |
| Figure 6 | Within-band effect = narrowing under this simulator; band vs block changes geometry and fragmentation; tier-3 descriptive; pairing and resampling stated | Results (simulation) | narrowed; separate width/fragmentation simulation and second profile **open** |

## 4. Reproducibility
| Item | Result | Where | Resolution |
|---|---|---|---|
| Release package | docs/RELEASE.md: data IDs and checksums, pinned commits, Python/R locks, per-run records, failures (Table S34, results/v3_failures.csv), pre-registration commits and times, regeneration commands. **V5:** clean environment (scripts/clean_env_check_v5.sh) reproduces ARI exactly and regenerates from the archived records the statistics and every number/table file byte for byte (one intermediate CSV with the same rows in another order) and Figures 2, 4, 5, 6 with identical text and numbers (5 and 6 pixel-identical, 2 and 4 differ in glyph rendering only); an earlier row-order difference in Table S26 found and fixed; Figure 1 regenerated on the second server from rebuilt inputs | Code availability; RELEASE.md | evidence; GitHub release tag and Zenodo DOI **open (authors)** |
| HiSTaR audit | Published median 0.65; official code median 0.519 (mean 0.504); port median 0.485 (mean 0.497); 36 paired runs, official - port +0.007 (SD 0.092) | Results; Table S32 | evidence |
| Spatial-MGCN audit | **V5:** per-epoch ARI for all 201 epochs on the 20 comparison sections and breast cancer (Table S36, Figure S5), rerun with the unchanged adapter and reproducing the stored final and label-selected ARI on 21/21; selected epoch 0 (untrained network) on 2 of 3 STARmap sections, median 6 on MERFISH, 29 on DLPFC. Commit cf4412d, DLPFC_test.py:125, HBC_test.py:123; 20 sections = seed 0 on DLPFC, STARmap, MERFISH; 23 sections = all but Stereo E10.5 E1S1; shared k-means seed across rules; script behaviour separated from the paper's workflow | Results | evidence |
| Reconcile Methods, captions, supplement | Native / port / wrapper / benchmark-assigned clustering distinguished; S24 references corrected. **V5:** BayesSpace square-lattice sensitivity reported (Results; Table S35): 2 of 3 Stereo-seq sections completed (E10.5 E1S1 exceeded 30 GB on every seed), mean ARI 0.362, rank 3 of 17; the contradicting Methods sentence corrected. Submission placeholders (authors, funding, release URL/DOI) remain **open (authors)** | Methods; captions | evidence |

## Reviewer summary
| Reviewer | V0 score | Status |
|---|---:|---|
| 1. Spatial transcriptomics and tissue biology | 7.0 | Resolved: provenance, both breast endpoints, Cavity, boundary/size, narrowed tissue claims. Open: independently annotated non-brain cohort. |
| 2. Biostatistics and benchmark design | 6.5 | Resolved: exploratory framing, group-level paired effects, DLPFC omission, group-level Figure 5F, both tuning arms, five-method claim. |
| 3. Unsupervised ML and spatial clustering | 7.5 | Resolved: crossed seeds, second clusterer, known K. Open (narrowed): separate width/fragmentation simulation. |
| 4. Research software and reproducibility | 6.0 | Resolved: release notes, failures, clean-environment check, HiSTaR and Spatial-MGCN audits. Open: public release tag and DOI (authors). |
