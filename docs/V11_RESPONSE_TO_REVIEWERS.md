# Manuscript V11 (SP-Ben-Main_v8 / SP-Ben-Supp_v8): status of every item of SpatialDomainBench_ONE_WEEK_PLAN.pdf

Written 2026-12-17. Tracker for the co-author. V11 starts from repository commit 28211fa, which already holds the co-author's Overleaf
commits 6dbea14 and a617e40. Overleaf had no newer commits when checked on 2026-12-17.

V11 at a glance:
- Main text: 21 pages, 7 figures. The new Figure 3 is "Sources of variation"; the simulation figure moved to the supplement.
- Supplement: 56 pages, 55 tables, 8 figures, 8 notes.
- Abstract: 200 words, counted on the printed PDF.
- Build: no undefined references; scripts/check_paper_numbers.py passes.
- The analysis plan (docs/plans, commit 755fdb3) was committed before N1 to N4 were run.

## N1. Variance shares. Done.

Script: scripts/v11_variation.py; lme4 check: scripts/v11_lme4_check.R. Table: Supplementary Table S14. Figure 3A.

| Model | Methods | Method | Method x section | Training seed | Clustering start | Clustering and scaling | Residual |
|---|---|---|---|---|---|---|---|
| A, Gaussian mixture | all 9 | 9 | 50 | 6 | 35 | - | - |
| A, Gaussian mixture | 4 learned | 1 | 65 | 11 | 23 | - | - |
| A, k-means (check) | all 9 | 28 | 40 | 5 | 27 | - | - |
| B | all 14 | 15 (12-27) | 29 | - | - | 18 (16-28) | 38 |
| B, without Leiden | all 14 | 17 | 31 | - | - | 14 | 38 |
| B | 4 learned | 4 | 44 | - | - | 13 | 39 |

- **Model A** decomposes the crossed design: seven sections, five training seeds, 20 single starts.
  - The estimates use expected mean squares. lme4 REML gives the same shares, to within 0.0 points.
  - Fitted per section, the method share (which then includes method x section) ranges from 14% to 82%.
- **Model B** decomposes the re-clustering records: 2,688 values.
  - Each of the seven groups is weighted equally. Intervals come from 2000 bootstrap resamples over groups.
  - Unweighted: method 16%, protocol 18%.
- **Reading, by the plan's rule:** protocol and method are about equal (18% and 15%), so the protocol is the headline and leads the abstract.
- **Caveats:**
  - The method share is small next to method x section: which method is better depends strongly on the section.
  - For the learned methods, the bootstrap interval of the method share is wide (1% to 29%).

## N2. Pair-swap rates. Done.

Supplementary Table S15; Figure 3B. The crossed set has 252 pairs, 90 of them close (gap < 0.05). The all-methods set has 2,184
pairs, 611 of them close.

| Repeat that differs in | Crossed: all | Crossed: gap < 0.05 | All 14 methods: all | All 14: gap < 0.05 |
|---|---|---|---|---|
| Single starts | 29 | 37 | 27 | 36 |
| Best of 20 starts | 17 | 23 | - | - |
| R mclust seeds | 20 | 25 | 18 | 21 |
| Training seeds | 23 | 29 | - | - |
| Other clusterer (mean of 7) | 39 | 45 | 38 | 48 |
| Unchanged vs z-scored (mean of 4) | 27 | 30 | 28 | 32 |

Reading: for close pairs, a single start reversed 1.28 times as many pairs as a training seed, and an R mclust seed 0.87 times as many.
The clustering step therefore decides the order of close methods about as much as training does.

## N3. Rank stability against the number of starts. Done.

Supplementary Table S16; Figure 3C. Each value is a mean over 500 draws.

| | 1 start | 3 | 5 | 10 | 20 | 50 | Two training seeds |
|---|---|---|---|---|---|---|---|
| Kendall tau | 0.43 | 0.53 | 0.58 | 0.63 | 0.64 | 0.63 | 0.54 (0.42-0.62) |
| Same first method (%) | 36 | 46 | 52 | 55 | 53 | 51 | 60 |

- From 5 starts on, the clustering step adds no more rank noise than a change of training seed.
- More starts never make the order fully repeatable. The 95% band at 20 starts is 0.50 to 0.77.
- The sentences are in Results, the Discussion (via the swap rates) and Table 2 row 1.
- **Item 6** (0.8-rule reference): two training seeds gave an overall Spearman of 0.88 (seeds 0 and 1). Over the ten pairs of seeds the range
  is 0.53 to 0.95 (median 0.84), and 4 of the 10 pairs are below 0.8.
  - This is in Results, next to the 0.8 rule.
  - No matching sentence exists in the Limitations, neither in V10 nor in Overleaf a617e40. The rule is stated in the Methods only, so
    nothing was removed.

## N4. Marker genes. Done.

Scripts: scripts/v11_mclust_refit.R and scripts/v11_markers.py. Supplementary Table S17; Figure 3D.

**Setup**
- Methods and data: GraphST and STAGATE on the 12 DLPFC sections, seed-0 embeddings.
- Clustering: R mclust 6.1.3, ten seeds. All 240 refits reproduced the stored ARI (max difference 5e-16).
- Note: the supplement names mclust 6.0.1 for the benchmark runs, and 6.1.3 reproduced those runs exactly.
- Markers: top 50 per domain (Wilcoxon, scanpy), domains matched with the Hungarian algorithm, compared by Jaccard overlap.

**Results**
- 1,080 pairs of fits. The median ARI difference was 0.02 (up to 0.27); 17 pairs gave identical partitions.
- Median Jaccard was 0.75 (GraphST 0.79, STAGATE 0.71).

| ARI difference between the two fits | Pairs | Median Jaccard (IQR) |
|---|---|---|
| < 0.05 | 746 | 0.89 (0.72-0.97) |
| 0.05 to 0.1 | 158 | 0.67 (0.57-0.72) |
| > 0.1 | 176 | 0.58 (0.49-0.61) |

The correlation between ARI difference and Jaccard was Spearman -0.83.

**Reading, by the plan's rule:** the medians of the lowest and highest bins differ by 0.31 (> 0.05), so the text says that the seed of the
clustering step changes the genes a user would report.

**Where it appears**
- A Results paragraph, citing InSTability.
- A Discussion sentence after the depth paragraph.
- Table 2 row 3 (why and evidence).
- Limitations: DLPFC and two methods.

## N5. Comparison table. Done.

- Supplementary Table S1 (first cited in the Introduction). Evidence per cell: docs/v11/n5_comparison.md.
- Studies compared: Yuan 2024, Hu 2024, Kang 2025, Descoeudres 2026, Sun 2026 and Wu 2026 (InSTability).
- The supplement has no bibliography, so the table names the studies by author and year; all six are cited in the Introduction.
- **For an author to check:**
  - Yuan 2024: the main text is paywalled. Columns 3 to 8 come from the supplement, the peer-review file and the code.
  - The two bioRxiv preprints were read through a fetch tool, not downloaded.
  - Descoeudres: the GitHub README quotes a newer abstract (31 methods, 94 sections) than bioRxiv v1, which the table uses.

## New Figure 3, simulation moved, HiSTaR shortened. Done.

- **Figure 3** "Sources of variation in spatial domain benchmarks":
  - Size: 170.6 x 87.5 mm. Panels: A, stacked bars; B, dot plot with the training-seed line; C, line with band; D, box and strip.
  - Colours: validated with the palette checker.
  - Later figures moved up by one.
- **Simulation:**
  - It is now Supplementary Figure S5 with Supplementary Note 6; the note is the full former paragraph plus the design.
  - Results keeps two sentences that cite panels A to D by letter.
  - Table 2 row 5, the Discussion and Data availability point to the supplement.
- **HiSTaR:** one paragraph at the end of the label-use subsection: official code median 0.519 against the reported 0.65; the port agreed
  (median 0.509). Details are in Supplementary Note 8 and Supplementary Tables S50 and S51. It is no longer a subsection.

## Text updates. Done.

- **Abstract:** the plan's template, filled with the numbers, 200 words. The phrasing was tightened to fit; no result was dropped.
- **Introduction:**
  - The sentence that begins "Compared with earlier benchmarks" now leads with the variance shares and swaps, then the R mclust seed, the
    training-seed comparison and the label screen. It cites Supplementary Table S1.
  - It is followed by a "We find that" sentence.
- **Results:** new subsection "Sources of variation and their effect on rankings" after the R mclust subsection, with N1 to N4 in that order.
- **Methods:** Additional analyses (xi) describes N1 to N4.
- **Discussion:**
  - The first paragraph opens with the shares and the swap rates.
  - A marker-gene sentence follows the depth paragraph.
- **Table 2:**
  - Row 1: number of starts (we used 20) and why: one start gives a less repeatable order than a training seed, and from 5 starts it does not.
  - Row 3: the swap table and Figure 3B; the marker result is added as a "why" because it changes with ARI.
  - Row 5: the supplementary simulation figure.
- **Limitations:** the re-clustering used seed 0; the shares rest on seven sections (noise model) and on the seed-0 embeddings (protocol
  model); the marker analysis covers DLPFC and two methods.

## Items 1 to 16

| # | Item | Status |
|---|---|---|
| 1 | S12 299 vs 294 (now S13) | Done. Duplicate rows in two seed files were counted twice. The table now has 294 embeddings (breast 14, Stereo-seq 42), 47 outside, 16% (unchanged) |
| 2 | S43 missing runs (now S48) | Done. Caption names them: E10.5 E1S1, all three seeds stopped out of memory; E10.5 E2S1, seeds 1 and 2 stopped after 2.4 and 0.8 h; hence 4 of 6 runs |
| 3 | SEDR reason | Done. Methods: the benchmark stored labels and scores but not embeddings, so the seed-0 embeddings were regenerated (63 from the crossed design) |
| 4 | Wrapper | Done. Both GraphST and STAGATE; Methods and Supplementary Note 3 now agree |
| 5 | Spatial-MGCN on breast cancer | Done. It used the DLPFC configuration, as on every dataset, not the repository's configuration for this section. Results and S46 (former S41) say so; the breast cancer row is one section with three seeds |
| 6 | 0.8-rule reference | Done (see N3). No Limitations sentence matched, so nothing was removed |
| 7 | Clean-environment check | See the section below |
| 8 | Whole-brain rule | Done. One sentence: k-means (0.83) and Leiden (0.80) meet the 0.8 rule there; R mclust does not |
| 9 | S14 Spearman blocks (now S19) | Done. New block (c) with the two 4 x 4 blocks, cited in Results |
| 10 | S11 last column | Done. Each embedding is compared with the training-seed SD of the same method and section: 43 of 63 above. 21 embeddings have a corrected SD of 0; of the other 42, 23 are above. Results uses 43 (was 38 against the pooled 0.013) |
| 11 | Page 1 | Done. Running header "Nucleic Acids Research, submitted manuscript", no page range, no copyright line |
| 12 | Unscaled to Unchanged | Done in Figure 4 (former 3) and its legend |
| 13 | Simulation panels by letter; 6B semicolon | Done. The supplementary simulation figure is cited by panel letter. The maps B title has no semicolon (also S6) |
| 14 | References | Done. One rule: three authors then et al. (27 entries changed; real second and third authors added for three). Hu 2024 supports the seed sentence; the Descoeudres record is correct. **To confirm:** do2026graphbg author "Tran" vs Crossref "Lan Tran" (left unchanged) |
| 15 | Unused macros, "lot" prefix | Done in the Overleaf package (scripts/package_flatten_v11.py): unused macros are dropped from numbers.tex and \lot... becomes \starts.... scripts/overleaf_unflatten.py maps it back. The repository keeps its names |
| 16 | Alt text | Done. Kept and shortened to one sentence each (also in figure_alt_text.md). **Conflict:** V9-G2 asked to delete the alt text from the legends. This list says keep it, so it is kept. Please confirm which you want |

## Clean-environment check (item 7)

Script: scripts/clean_env_check_v11.sh. Log: results/clean_env_check_v11.txt. Result: passed (run of 2026-12-17 at commit 7d51a95, about 3 h; most of it was v6_boundary_physical.py).

- Part 1: the venv was rebuilt from the lock (Python 3.13.16); linear diffusion and PCA gave the recorded ARI exactly (0.588019 and 0.487628).
- Part 2: 34 scripts ran in that venv on the archived records, including the V11 analyses (v11_variation, v11_markers check and summary, v11_macros) and every _v11 figure script.
- Part 3: every macro file and every supplementary table built from run records came out byte for byte identical (403 tracked files under results/ and docs/figures/ unchanged), including the boundary-depth tables of V6 and V9 that the first run had not regenerated. The 16 regenerated figure PDFs are pixel-identical at 150 dpi (only the PDF metadata changes): main Figures 2 to 6 and Supplementary Figures S1, S2, S4, S5, S7 and S8, plus older versions.
- Five files differ, none used in the manuscript: four PNGs of V2 (sizes differ by a few pixels) and results/mclust_perturbations_long.csv (same 5,600 rows and values in a different row order). Copies are in results/clean_env_v11_diffs; the committed versions were restored.
- Not regenerated: Figure 1, Figure 7 and Supplementary Figures S3 and S6 are domain maps coloured from stored renderings; Supplementary Tables S1 (comparison), S3 (provenance) and S55 (failure summary) are compiled by hand. The Data availability paragraph now says exactly this.

## Figure fixes (plan pages 6 to 11). Done, except where marked

Two helpers redrew the figures from new _v11 scripts; the V10 scripts are unchanged. Figure numbers below are those of the plan (V10).

**Partly done**
- **F2-4:** the C box is labelled "Cortex". The A and B boxes have no free side within 1 mm, so the legend names them.
- **V9-G9 (Fig. 5):** box padding is 1.2 mm sideways but 0.35 to 0.45 mm above and below. 1 mm would need taller rows.
- **Fig. 4 box padding:** 1.1 mm sideways, 0.7 mm above and below, limited by the rows.
- **V10-G2 (Fig. 7):** the first-row letters stay under the method key.
- **V10-G3 deviation:** on the dark STARmap 0.72 cell the underline is white, because it takes the text colour.

**Done**
- Fig. 1: arrows; E text; half-eyes; no white lines; tapered brain stem; letter position.
- Fig. 2: C box outside the cells; E x limits; PuOr bar under C; no lower-case swatch keys.
- Fig. 3 (now 4): no "+"; C title; one x for all keys; "Unresolved" in light grey; gap above the whole-brain row; "Unchanged".
- Fig. 4 (now 5): box labels; colour bar under A; ring and dot in D; whiskers.
- Fig. 5 (now 6):
  - headers at 90 degrees;
  - column best bold and underlined;
  - ring and dot in F;
  - "BANKSY lambda = 0.8" in F and Table 1;
  - D title;
  - n.a. row;
  - E key.
- Fig. 6 (now 7) and S6: no annotation white with an outlined key swatch; short B title.
- Fig. 7 (now S5): y limit 1.03; titles without commas.
- Graphical abstract: centring, weight, 14 pt, linked arrows.
- S2: diamond on top.
- S3: Sclerotome orange, grouped key.
- S7 (now S7, Spatial-MGCN): final-epoch circles spread; keys.
- S8 (depth, former S7): dataset colours, direct labels, ticks, dodged markers, thin bars.

**Not changed**
- The Fig. 5 (now 6) axis labels keep commas inside brackets.
- The S5 (simulation) key stays inside the plot (accepted in V9-G11).

## Admin. Not done (needs the authors)

- Author fields, CRediT, funding and the AI-use statement: author input needed.
- GitHub/Zenodo release with a DOI and the per-run labels: needs your approval before anything is published. Data availability still has
  the two \todo placeholders.

## Process notes

- A slip, now fixed: bare `python3` on this server resolves to ~/shared_disk/miniconda3. Some read-only JSON parsing in this session, and by
  one helper, ran with it before this was noticed.
  - Nothing was written there.
  - All analysis scripts ran with the project environment.
