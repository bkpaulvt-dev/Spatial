# Manuscript V9 (SP-Ben-Main_v6 / SP-Ben-Supp_v6): status of every item of the V8 to-do PDF

Written 2026-12-10. This is an honest tracker for the co-author. "Done" means the change can be seen in the V9 PDFs. The items are those
of SpatialDomainBench_V8_todo.pdf. The plan for the three runs, and its amendment 1, were committed before any result was seen (4bf3353,
169b900). The Overleaf project was fetched before editing: it was still at the co-author's dc3ad24, and both co-author commits (d928ffa
and dc3ad24) are included.

V9 at a glance:
- main text 20 pages with seven main figures (V8: 17 pages, six figures); supplement 45 pages, 48 tables and 7 figures;
- abstract 199 words;
- no undefined references; scripts/check_paper_numbers.py passes;
- the Overleaf package builds to the same text as the repository sources.

## 1. Runs

### Run 1: re-clustering the saved embeddings. Done.

**What was run**
- 312 seed-0 embeddings of 13 methods on the 24 sections. The planned number was 336, but SEDR's regenerated runs failed in its own
  R mclust call, so SEDR is missing (stated in Methods, check viii).
- Each embedding was z-scored and cut to its top 20 PCs, then clustered four ways:
  - the 20-start Gaussian mixture;
  - k-means with 50 starts (20 starts kept as a check);
  - Leiden with a resolution search to K;
  - R mclust EEE initialised on all observations.
- These four are compared with the benchmark's own clustering, the 20-start mixture on the unscaled embedding.

**Results**

| Clusterer | Spearman with the benchmark order | Rank of linear diffusion | Top method |
|---|---|---|---|
| Benchmark GMM | (reference) | 1 | linear diffusion |
| GMM, z-scored | 0.52 | 4 | BANKSY λ = 0.2 |
| k-means (50 starts) | 0.45 | 3 | BANKSY λ = 0.8 |
| Leiden | −0.15 | 11 | HiSTaR |
| R mclust | 0.36 | 7 | STAGATE |

- **Figure 4B-style verdicts** (linear diffusion minus each method, hierarchical bootstrap):
  - linear diffusion was ahead of 5, 6, 1, 2 and 1 methods under the five clusterers;
  - no method was ahead of it under the benchmark GMM, the z-scored GMM or k-means;
  - 6 methods were ahead of it under Leiden (HiSTaR, GraphST, STAGATE, SpaceFlow, DeepST and CCST);
  - 2 were ahead of it under R mclust (STAGATE and BANKSY λ = 0.8).
- **Per dataset**, the Spearman correlation with the benchmark order was:
  - DLPFC −0.03 to 0.71;
  - STARmap 0.46 to 0.68;
  - MERFISH 0.54 to 0.95;
  - breast cancer −0.11 to 0.14;
  - Stereo-seq −0.16 to 0.05.
  11 of the 20 values are below 0.5.
- **Whole-brain MERFISH** (9 methods with embeddings, 3 sections): linear diffusion ranked 1st to 3rd, and the Spearman correlation was
  0.52 to 0.75.

**Checks**
- Re-running the benchmark GMM reproduced the stored labels: mean absolute ARI difference 3e-5 over 312 embeddings.
- k-means with 20 starts against 50 starts: mean absolute difference 0.015 (largest 0.458).
- Leiden did not reach K on 25 embeddings (AnisoST, HiSTaR, SpaceFlow and Spatial-MGCN). These are kept and scored as they are.

**Where it is in the paper**
- The order changed, so, as the to-do asked, this is now **main Figure 3**. The old Figures 3 to 6 are now 4 to 7.
- Results paragraph; Methods "Further checks" (viii); Table 2 row 9; Limitations; abstract; Discussion opening.
- Supplementary Tables S14 (verdicts), S15 (per dataset) and S16 (whole-brain).
- The abstract's k-means sentence was replaced: "four other clusterers reordered the methods (Spearman correlation with the benchmark
  order −0.15 to 0.52)".

### Run 2: spread of the 20-start protocol. Done.

- 200 single starts on each of the 63 crossed-design embeddings; 50 random sets of 20 per embedding (10 disjoint sets as a check).
- SD of the best-likelihood pick, compared with the to-do's reference values:

  | | SD |
  |---|---|
  | Single start (reference 0.045) | 0.045 |
  | Best of 20, our protocol | 0.024 (median 0.021; disjoint sets 0.025) |
  | R mclust seeds (reference) | 0.031 |
  | Training seeds (reference) | 0.013 |

- Other results:
  - the mean range of the pick was 0.083;
  - 38 of the 63 embeddings had an SD above 0.013 and 18 above 0.03;
  - the largest SD was 0.114 (BANKSY λ = 0.8 on STARmap).
- In the paper: Results (after the Figure 2E sentence); Methods "Further checks" (ix); Supplementary Table S11.

### Run 3: depth thinning. Done.

- Thinned to 300, 1000 and 3000 counts per spot (3 seeds each), plus full depth, on:
  - breast cancer block A section 1;
  - Stereo-seq sections E9.5 E1S1, E10.5 E2S1 and E10.5 E1S1.
- Linear diffusion and PCA were each run with matched clustering.
- Gain of linear diffusion over PCA: −0.065 at full depth, +0.039 at 3000, +0.125 at 1000 and +0.206 at 300 counts. At 300 counts it
  was larger than at full depth on 4 of 4 sections. The plan's prediction is supported.
- In the paper:
  - Supplementary Figure S7: gain against median counts, together with the five real datasets (medians read from the QC table);
  - Supplementary Table S47;
  - Methods "Further checks" (x);
  - the Discussion paragraph that asked for a depth-matched comparison now reports this result.

### Optional 4: matched clustering for the added methods and the whole-brain sections. Done from existing records. Hemisphere crop not run.

**Added methods** (linear diffusion minus method, 24 sections):

| Method | Matched clustering | Own clustering (Supplementary Table S30) |
|---|---|---|
| CellCharter | +0.040 (+0.006 to +0.077) | +0.094 |
| MENDER | +0.043 (−0.015 to +0.101), **unresolved** | +0.123 |
| PRECAST | +0.155 | +0.159 |
| DR-SC | +0.167 | +0.147 |
| SpatialPCA | +0.188 | +0.208 |

- Under matched clustering, linear diffusion can no longer be separated from MENDER. The text now says the added methods' gaps are all
  resolved only with their own clustering. These values are Figure 5D.

**Whole-brain sections**
- With each method's own clustering, linear diffusion was 5th of 14 (0.420), behind SpaceFlow, NichePCA, MENDER and CellCharter.
- With matched clustering it was 3rd of 13, behind CellCharter (0.433) and STAGATE (0.422). BASS has no embedding, so it has no matched
  result.
- In the text and in Figure 5E (the open diamond is the matched median).

**Not run**
- The hemisphere crop. There is nothing to crop: the released Zhuang-ABCA-1 sections are already one hemisphere. The left–right
  coordinate stops at the midline in all 129 registered sections, so the straight edge of the Figure 6B maps is the midline, and the
  caption now says so.

### Optional 5: HER2 cohort. Not done.

- Not run in V9.

## 2. Text and admin items

| Item | Status |
|---|---|
| Author fields (names, affiliation, email, CRediT, funding) | **Open, for you.** The [TODO] placeholders are still on page 1. |
| Code release: per-run labels | **Done, not yet uploaded.** results/release/run_labels.npz (12.7 MB; 3432 runs; default and matched labels) with run_labels_index.csv (scripts/v9_export_labels.py). It is too large for git and is meant for the Zenodo archive. It does **not** contain the original DLPFC runs behind Figure 6A and Supplementary Figure S3, which are not on DeepMed2 (see section 4). |
| Code release: rename files carrying review or version labels | **Done for the manuscript source; not done for the code repository.** The Overleaf/source package has one results/numbers.tex, supp_labels.tex, table files without v2_…v9_ or run codes, and figures named figure1–7, figureS1–S7 and graphical_abstract. Renaming the scripts (v7_numbers.py, review_*.py and so on) would break the provenance of every earlier version, so it is left for the release tag. |
| Why HiSTaR | Done (Methods): it was the starting point of the study, not chosen from the results. |
| Source tables | Done. Leave-one-out S21; stopping rules S40; simulation S35; R mclust "16% outside" S12 (47 of 299; DLPFC 29/168, MERFISH 11/70, Stereo-seq 7/43, breast cancer 0/18); k-means Spearman values S13; "none of 515 runs collapsed" S36. |
| "None of 515 collapsed" vs the failed SpatialPCA BaristaSeq runs | Done. The failure on BaristaSeq Slice_1 was an R syntax error in our wrapper on the first attempt; the rerun finished. Table S36 lists finished, failed and retried runs per method. **Correction:** the V8 claim that SpatialPCA put "73–92% into one cluster" on BaristaSeq counted the unlabelled cells (label −1) as a cluster. The text now reads: SpatialPCA's own quality filter left 73–92% of the BaristaSeq cells without a label (scored as wrong), which we regard as a failed run rather than a result. |
| BASS on MERFISH 0.582 vs 0.561 | Done. The text names the protocol of each: the standardised multi-section runner vs single-section BASS in its published pipeline (the main comparison). |
| Spatial-MGCN 0.471 vs 0.489 | Done. The Table S38 and S40 captions say that these are two run sets: seed 0 of the benchmark vs three seeds on 23 sections. |
| DLPFC median selected epoch 29 vs 29.5 | Done: 29.5 everywhere (the macro was printed with integer rounding). |
| BayesSpace lower limit +0.0005 vs +0.001 | Done: limits close to zero are printed to four decimals (+0.0005). |
| Overfull equation | Done (page 3). One overfull box remains in the template's page-1 furniture (not visible); three small ones remain in the supplement (two long file names in table cells, 1–7 pt; one 18 pt vbox near the methods table). |
| Supplement order | Done. Numbered by first citation (scripts/v7_renumber_supp.py) after every addition. |
| Internal names (configs/, scripts/, docs/, code names) | Done in the PDFs: plain names in the supplement and its tables (for example, the Allen completion table now shows display names). Comment lines that name scripts are dropped from the source package. |
| Source upload without paper_macros_review and versioned macro files | Done in deliverables/overleaf_V9 (scripts/package_flatten_v9.py). The repository's own paper/ folder keeps the original files for provenance. |
| "Volume, Issue" header | Done (V9 running head: "Nucleic Acids Research, submitted manuscript"). |

## 3. Figures

All figures are redrawn to the V9 specification:
- real Arial (pdffonts shows only ArialMT and Arial-BoldMT);
- 8 pt labels, 9 pt bold titles, 10 pt bold panel letters, nothing smaller;
- 185 mm wide;
- 2 mm spacing and 1 mm margins;
- the to-do's palettes, one highlight style and the family keys.

The shared style file is scripts/figstyle_v9.py. Main figures are placed at their natural size. The table below uses the V9 figure
numbers; the to-do's item names refer to the V8 numbers.

| V9 figure (V8 number) | Items | Status |
|---|---|---|
| Fig 1 | NG-3, NG-10, F1-N1 to N12, R1-1/2/4, F1-3, F1-11, F1-12, F1-13 | Done. **Partly done:** NG-9 ("Mouse hypothalamus" wraps to two lines in a 19 mm column; metrics take three lines). R1-3: panel D has the largest maps, but its column is as wide as the others because F1-N11 asks for equal columns. **Check:** F1-N6 was done as written, but its navy tint bars are the training-free family colour, which breaks the "no family colours in icons" rule; switching them to grey is one line. **Data:** the D embedding is linear diffusion on 151673 (t-SNE view), because the HiSTaR 151669 embedding is not on the server; the caption says so. |
| Fig 2 | NG-4/5/7/8/9/10, F2-N1/2/3/5, new D and E | Done. Fig 2 is now 194 mm tall: at 8 pt the dataset columns need 14.5 mm, so the panels are laid out as A, B / C, E / D. B drops its all-n.a. STARmap column. **Partly done:** F2-N4 (two labels became keys in the panel titles; a label beside an inner cell would cover values). Values inside one-row boxes sit 0.7 mm from the box line. 2D: 317 of 336 embeddings have a range above 0.03. 2E: +0.016 on average; 11 of 14 methods positive. |
| **Fig 3 (new)** | Run 1 | New: rank bump chart, differences per clusterer, Spearman per dataset. |
| Fig 4 (V8 Fig 3) | F3-N1 to N4, new D | Done. D shows default (open circle) and matched (filled circle) means. |
| Fig 5 (V8 Fig 4) | F4-N1 to N4, NG-6, new D, E, F | Done. **Check against the to-do:** NG-4, NG-7 and NG-10 were applied as the general style spec only. NG-8 is not fully met: the cells are 9 mm wide but 4.4 mm tall, because 17 rows at 9 mm would need 153 mm. D is matched clustering (MENDER unresolved); E is own clustering with the matched median marked; F is equal tuning. |
| Fig 6 (V8 Fig 5) | F5-N1, N2, N3, NG-7, NG-9 | Done. OLF has its own colour (#882255). The straight right edge is the midline (one hemisphere; see Optional 4). |
| Fig 7 (V8 Fig 6) | F6-N1 to N4, NG-5, NG-10, C as box-and-strip | Done. The C values per tissue were recomputed and match the stored means to 1e-12. |
| Graphical abstract | GA-1 to GA-4 | Done: 12 words at 12 pt; no numbers or title. |
| S1, S2, S4 | S-6, S-7, FS-4, FS-5, S-8 | Done. S2 adds breast cancer and Stereo-seq rows; R mclust was never run on those two, so they have no open circle (stated). **Caption correction:** AnisoST with R mclust on the three STARmap sections gave 0.063, 0.002 and 0.029, not "about 0.06" on all three. |
| S3, S5 | S-2, S-3 | Done. S3 is 116 mm tall. |
| S6 | S-4 | Done. Letters A–D; all 21 stored best epochs equal the per-run maximum. |
| S7 (new) | Run 3 | New. |

## 4. Things you should know

1. **The DLPFC maps are recoloured rasters.** Figure 6A, Supplementary Figure S3 and the Figure 1 maps are the archived renderings,
   recoloured pixel by pixel. The per-spot labels of those original DLPFC runs are not on DeepMed2. The Allen maps were fully recomputed.
2. **BayesSpace is counted as unresolved everywhere.** It runs on the Visium datasets only. This changed some counts; for example, the
   analysis without method-drawn labels now has 5 methods with linear diffusion ahead, not 6.
3. **The vcCavRho value is kept at 0.74, not the 0.75 in your edit.** The exact value is 0.7357, so 0.75 was a rounding slip.
4. **The class file.** The repository now uses your v1.5 oup-authoring-template.cls and bst, the same as Overleaf. Tectonic's bundled
   v1.0 gave different page breaks.
5. **The SEDR mclust fix was not applied** (not approved), so SEDR is missing from Run 1.
6. **Seven main figures.** Making Run 1 a main figure adds one; if NAR's limit or the story needs six, Figure 3 can go back to the
   supplement with no change to the text other than the references.

## 5. Still open

- Author fields; GitHub/Zenodo DOI and the upload of the per-run labels; HER2 cohort (optional); code-file renaming at the release tag.
- The figure points marked "check" or "partly done" above.
