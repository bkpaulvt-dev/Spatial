# Manuscript V12 (SP-Ben-Main_v9 / SP-Ben-Supp_v9): status of every item of SpatialDomainBench_V11_final_list.pdf

Written 2026-12-18. Tracker for the co-author. V12 starts from the co-author's Overleaf commit 3be662f, merged into the repository
(commit 49c7eda) with no conflicts.

V12 at a glance:
- Main text: 22 pages, 7 figures (V11: 21 pages). Supplement: 56 pages, 55 tables, 8 figures, 8 notes.
- Abstract: 200 words, counted on the printed PDF.
- Build: no undefined references, no page past the text block; the Overleaf package compiles to the same text.
- No new method runs. One new check was run for item 10 (two mclust versions on one section).

## One result to read first

Item 5 changed a sentence of the paper. Over all nine methods, a clustering start reverses about as many pairs of methods as a training
seed. Among the four learned methods alone, the training seed reverses more:

| Share of pairs reversed (%) | 9 methods: all pairs | gap < 0.05 | gap >= 0.05 | 4 learned: all pairs | gap < 0.05 | gap >= 0.05 |
|---|---|---|---|---|---|---|
| Two single starts | 29 | 37 | 25 | 24 | 34 | 19 |
| Two best-of-20 picks | 17 | 23 | 15 | 13 | 23 | 10 |
| Two R mclust seeds | 20 | 25 | 17 | 19 | 19 | 19 |
| Two R mclust seeds, without STARmap | 23 | 29 | 20 | 23 | 23 | 23 |
| Two training seeds, best of 20 starts each | 23 | 29 | 21 | 31 | 43 | 25 |
| Two training seeds, ARI averaged over 20 starts | 17 | 22 | 14 | 21 | 25 | 19 |

- Five of the nine methods are training-free, so they dilute the training-seed rate.
- The learned set has only 42 pairs, 15 of them close.
- The result is not specific to the seed-0 embeddings: over the embeddings of all five training seeds, single starts reversed 23.7% of
  the learned pairs (close pairs 33%).
- Changed for this: abstract, Introduction (last paragraph), Results, Discussion and row 3 of Table 2. The advice is now to report both seeds.

## Items 1 to 14

| # | Item | Status | What was done |
|---|---|---|---|
| 1 | S1, Yuan 2024 | Done, one limit | Cell is "34 + 22 / 7": 34 sections and 22 further sections, seven technologies. The paywall sentence is deleted. **The main text is closed access and we did not read it.** The cells come from the abstract, the Supplementary Information, Supplementary Table 1, the peer-review file and the released scripts. An author with access should check the row. |
| 2 | S1, Kang 2025 | Done | Neither the paper, its supplement nor its released code states whether one trained embedding was reused. A footnote says so, and the Introduction now says only that they applied four clustering algorithms to the embeddings of graph methods. |
| 3 | S1, SACCELERATOR | Done | Nine technologies: eight named in the Results and osmFISH in the Methods. |
| 4 | S1, this study | Done | Limits are in the cells, with the wording of the list. |
| 5 | S15 | Done | Learned-only rates, gap >= 0.05 column, R mclust without STARmap with a note, training seeds on start-averaged ARI. |
| 6 | S14 | Done | Seven per-section method shares: 34, 43, 58 (DLPFC 151507, 151669, 151673), 67 (STARmap), 82 (MERFISH), 25 (breast cancer), 14 (Stereo-seq). With best-of-5 picks the start share falls from 35% to 13% (learned methods 23% to 9%). |
| 7 | S16, S17 | Done | S16: Kendall range of the ten seed pairs, 0.42 to 0.62. S17: GraphST 0.79, STAGATE 0.71; overlap with the manual layers 0.55 (GraphST 0.54, STAGATE 0.55). |
| 8 | S4, STAGATE | Done | The row now says one test embedding, DLPFC 151673, as Supplementary Note 3 does. GraphST stays at two. |
| 9 | Figure 3A | Done | 9 and 6 are printed in the bars; 1 and 4 stand left of the bars, because their segments are narrower than a digit. The legend says so. |
| 10 | R mclust version | Done | The refits used 6.1.3; the seed experiment used 6.0.1. Refitted with both versions, the 20 fits of section 151673 gave identical labels (results/markers/mclust_version_check.csv). All 240 refits reproduced the stored ARI. Stated in Methods (xi) and in the S17 legend. |
| 11 | Ratio 0.87 | Done | Ratios are taken from the rounded rates: 1.28 and 0.86. |
| 12 | Names | Done for what the paper uses | docs/earlier_benchmarks.md; the three macros no longer contain "Lot". Every script, table and figure made for V11 has a plain name. The Overleaf package has no version label in any file name. Open: older scripts in the repository (v3_ to v10_) keep their names until the release is built. |
| 13 | S3 | Done | Shrunk to its page. scripts/check_text_block.py finds no page past the text block. The S4 caption, which then stood alone under S3, starts the next page. |
| 14 | Unfinished fields | **Needs the authors** | Author names, department, university, country, email, GitHub release URL, Zenodo DOI, acknowledgement wording, CRediT, funding. |

## Figures

The list refers to a figure report with exact sizes and colour codes. **We did not have that report.** The fixes follow the wording of the
list; where it gives no value, ours is in the table.

| Fix | Status | What was done |
|---|---|---|
| 1. Fig. 3D n labels | Done | In the tick labels, for example "Below 0.05 (n = 746)". |
| 2. Fig. 3A key and interval lines | Done | Two-column key under panel A; interval lines in the orange of the share they belong to. |
| 3. Fig. 3A colours | Done, **our colours** | Clustering start #8C2D78, clustering and scaling #D55E00, residual #D0D0D0. The smallest difference between any two colours for colour-blind readers rose from 4.9 to 11.8 (target 8). |
| 4. Fig. 3B and C | Done | Rows sorted by the rate over all pairs; key reworded; label in C is "Training seeds". |
| 5. Fig. 3, small | Done, **two phrases are our guess** | Headers "Crossed design" and "Re-clustering"; circles 0.8 mm higher; shorter titles; 172.0 mm. The list does not say which two legend phrases to change; the legend now describes the two designs by name and defines close pairs. |
| 6. Fig. 5D | Done | Plot runs to the right edge of panel C; default and matched keys beside the title, family colours in one row under it. |
| 7. S8 | Done, **our colours** | Black labels on white with the marker of each series. Dataset colours are no longer brain-region colours: DLPFC #333333, STARmap #C98500, MERFISH #7B3FA0, breast cancer #D81B60, Stereo-seq #1E88E5. |
| 7. S5C, S3, S7 | Done | S5C key between two grid lines; S3 "No annotation" white with a grey outline in the key; S7 titles "DLPFC (n = 12)". |
| 8. Title position | Done | Every title starts 4.5 mm right of its letter, on the same line, in all figures (S1 has letters only). |
| 8. Fig. 6 axis labels | Done | "Mean ARI of 3 seeds per section (own clustering)" and "Mean test ARI (18 sections and 3 seeds)". |
| 8. Fig. 1B arrow | Done, **our reading** | 1.0 mm of white to the brain and to the section. The list does not say what was wrong with the arrow. |

## Also fixed

- S15 legend: 1000 random sets, not 50.
- Legends of S21 and S24: a missing space after a table number.
- Every number the co-author typed into the Overleaf text was recomputed from the records and is correct. The S11 counts and the marker-gene shares are now macros.

## Clean-environment check

Run on commit 615f87a in an environment rebuilt from the lock file (results/clean_env_check_all.txt). It passed:
- The ARI of linear diffusion and PCA on DLPFC 151673 equals the recorded values exactly.
- Every macro file and every table built from run records is byte-identical.
- Figures 2 to 6 and Supplementary Figures S1, S2, S4, S5, S7 and S8 are pixel-identical.
- Five files differ, none used in the manuscript, the same five as for V11: four PNGs of V2, and results/mclust_perturbations_long.csv.
- One script was not rerun: v6_boundary_physical.py (2.6 h; Supplementary Table S37). It passed the V11 check, and the script, its outputs and the
  package lock have not changed since.

## Open questions for the authors

1. The fields of item 14.
2. Read the main text of Yuan et al. 2024 and confirm the S1 row.
3. Keep or delete the "Alt text:" sentences in the figure legends.
4. Reference 21 (GraphBG): the author is printed as "Tran, T. P. L."; confirm against the preprint.
5. GitHub release and Zenodo deposit: not made. They need the authors' approval.
