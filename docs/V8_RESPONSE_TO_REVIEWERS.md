# Manuscript V8 (SP-Ben-Main_v5 / SP-Ben-Supp_v5): what changed since V7, and what is still open

Written 2026-12-06. This is an honest tracker. "Done" means you can see the change in the V8 PDFs. The item IDs are those of the
5 December to-do PDF; the full V7 audit is in docs/V7_RESPONSE_TO_REVIEWERS.md. V8 adds the full figure redraw and the text items that
could be computed without the B1 reclustering run.

## 1. Figure redraw (palette and plan of the to-do PDF)

**Shared style.** All figures share scripts/figstyle_v8.py:
- width 171.7 mm, Liberation Sans (Arial is not installed on DeepMed2; Liberation Sans has the same metrics);
- 7 pt ticks, 8 pt axis titles, 10 pt bold panel letters;
- family colours from NPG: deep #E64B35, statistical #4DBBD5, training-free #3C5488;
- colour maps: YlGnBu for accuracy, OrRd for variance, PuOr for signed changes, viridis for layers;
- error colours #8E0152, #D9D9D9 and #F7F7F7.

| Figure | Script | What changed |
|---|---|---|
| Fig 1 | make_fig1_pipeline_v8.py | Methods now "Released code (HiSTaR port, CCST re-implemented)". † marks methods that give labels only (SpaGCN, BASS, BayesSpace). Separate domain palette (Tol muted). The 20-start strip has a 0–1 axis. The bootstrap tree has 7 nodes. Metrics fit on one line with "(Supplementary)". Embryo label moved. "Annotated K given". Icons unchanged. |
| Fig 2 | make_fig_robust_v8.py | OrRd/PuOr heat maps with values to 2 decimals. Rotated headers with section counts. The All column is set apart. STARmap is n.a. in B (excluded from All). Boxes on the cases the text discusses. A 0.03 mark on the colour bar. |
| Fig 3 | make_fig_protocol_v8.py | New design: (A) heat map of matched minus default ARI per dataset; (B) overall change with 95% interval; (C) share of the 24 sections where matched clustering is higher, equal or lower. Holm-adjusted Wilcoxon: 0 of 16 below 0.05. |
| Fig 4 | make_fig_accuracy_v8.py | (A) YlGnBu heat map with Brain and Other means; the best value in each column is boxed. (B) Bootstrap densities with 95% intervals; unresolved intervals are light, which includes BayesSpace. (C) Rank-probability heat map. |
| Fig 5 | make_fig_maps_v8.py | DLPFC maps use a viridis layer palette, with a separate misassigned colour. Allen MERFISH maps are recomputed from the stored labels and have direct labels on the five largest regions. The misassignment maps are in Supplementary Figure S5. |
| Fig 6 | make_fig_simulation_v8.py | Family colours throughout. (C) Points are filled when the interval excludes 0. (D) Heat map of single values. (E) Four example simulated tissues. |
| Graphical abstract | make_graphical_abstract_v8.py | Redrawn: the 20-start strip (0.23 to 0.67) and the forest of 16 comparisons ("0 of 16 significant after Holm"). |
| S1–S5 | make_figS_v8.py, make_figS3_maps_v8.py, make_fig_maps_v8.py | **S1:** panel letters A–E. **S2:** STARmap ticks BZ5/BZ9/BZ14, a Bregma axis label, and the best-likelihood fit shown as a dark diamond (not blue). **S3:** legends for the breast classes and Stereo-seq tissues. **S4:** defines boundary spots and gives exact Wilcoxon P values (boundary +0.025, P = 0.034; interior −0.003, P = 1.0; 22% of spots are boundary spots). **S5:** misassignment maps. |

**Honest note on the maps.** The cluster labels of the original DLPFC runs (results/runs, results/cache) are not on DeepMed2. So:
- **Figure 5A and Supplementary Figure S3** were made by recolouring the rasters of the archived V7 PDFs, mapping each pixel to the nearest old palette colour. Their titles (ARI, % misassigned) are copied from the archived figures. The scripts assert that the palette fits.
- **Figure 1** maps are recoloured from the archived raster in the same way.
- **The linear diffusion 151673 map** was rerun (deterministic); its ARI is 0.588, which matches the archived 0.59.
- **The Allen MERFISH maps** were fully recomputed.

## 2. Text items done in V8

Numbers come from scripts/v8_numbers.py, which writes results/paper_macros_v8.tex.

- **T63/T65.**
  - Mean SD over 20 starts: 0.05.
  - Mean difference between two starts: 0.05.
  - Best of 3 starts: 0.04. Best of 5 starts: 0.05.
- **T37.** The top five methods are in the same order under NMI.
- **T24.** The Stereo-seq diagonal tie is stated: the 6th and 7th neighbour are tied in 97% of bins.
- **T26.** "No method returned identical results for all seeds on every section" (checked: none of the 16 methods does).
- **T97.** The Limitations now add "no method fixes all its random seeds internally (Methods)" after the one-seed sentence.
- **Data availability.** One sentence states that the V8 figures were redrawn from the same records and that the DLPFC maps (Figures 1 and 5A, Supplementary Figure S3) were recoloured from the earlier rendering, because the per-run labels are not on the second server.
- **N-T4.** The NichePCA gain macro is now exactly 0.000.
- **Bootstrap draws.** The draws were saved (results/v8_boot_draws.npz) by rerunning stats_cluster_aware.py unchanged with hooks; they reproduce results/stats_cluster_aware.json exactly.
- **Figure references.** Figure 3 references were updated to the new panels (A heat map, B/C overall change). "Figure 3F" in the supplement is now "Figure 3B".
- **Placement.** All main figures are placed `[tp]` so that none floats after the references.

**Checks.**
- scripts/check_paper_numbers.py: 6/6 claims match.
- Builds: main 17 pages, supplement 36 pages; no unresolved references.

## 3. Figure items from the V7 audit: status in V8

| ID | V8 status | Note |
|---|---|---|
| F1-1 | Done | "Released code (HiSTaR port, CCST re-implemented)" |
| F1-2 | Done | 7 nodes, labelled donors / datasets |
| F1-3 | Done | Tol muted domain palette |
| F1-4 | Done in V7 | CC BY 4.0 |
| F1-5 | Done in V7 | |
| F1-6 | Done | 0–1 axis |
| F1-7 | Done | Preprocessing text removed from the drawing; the Methods give the details |
| F1-8 | Done | † marks SpaGCN, BASS, BayesSpace |
| F1-9 | Done | Label moved |
| F1-10 | Done | "(Supplementary)" |
| F1-11, F1-13 | Not done | Icons unchanged |
| F1-12 | Partial | Panel B relaid out; some space remains |
| F2-1…F2-8 (now Fig 4) | Done | New design. The headers no longer break. No triangles. The rank probabilities are a heat map. BayesSpace is light (unresolved). Colour bars are under the panels. |
| F3-1, F3-5 | Done in V7 (caption) | |
| F3-3 | Done | Viridis layers |
| F3-6 | Done | Misassignment maps are in S5 |
| F4-2 | Partial | The SD is in the text (macro), not in the figure |
| F4-3 | Done | STARmap n.a. |
| F4-4 | Done | Values to 2 decimals; 10 of 14 negative, as in the text |
| F5-1, F5-3, F5-5 | Done | Figure 3 is redesigned; there are no dumbbells |
| FS-1 | Done | S1 panel letters |
| FS-2, FS-3 | Done | |
| FS-4 | Not done | Breast and Stereo-seq are not added to S2 (S2 stays 3×3) |
| FS-5 | Partial | AnisoST label and HiSTaR line are present; the clustering wording is unchanged |
| FS-6 | Done | Legends added |
| FS-7 | Done | Boundary spots are defined; exact P values are given |

## 4. Still open (unchanged from V7 unless stated)

- **B1 reclustering.** Still running (review_scratch/b1_regen.sh). On 6 Dec there were 205 records; Spatial-MGCN was running.
  - SEDR fails in its unmodified R mclust call on 24 of 24 jobs. The fix is not approved, so SEDR will be missing.
  - The reclustering analysis itself is not written yet.
- **Not done:** B2, B4a, B5 (scaling, matched clustering of the added methods, Novae), B6, B8–B13.
- **Partial:** B7 and B10.
- **T19** is not changed: the BANKSY text matches the settings that were run.
- **T20** is not changed: the NichePCA claim could not be checked here.
- **T31** needs the authors.
- **Author items:** author details, funding, CRediT, release link/DOI, two references to verify.
