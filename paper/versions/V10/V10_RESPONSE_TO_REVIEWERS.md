# Manuscript V10 (SP-Ben-Main_v7 / SP-Ben-Supp_v7): status of every item of the co-author's list of 11 December

Written 2026-12-14. Honest tracker for the co-author. V10 is built on Overleaf commit 0e69e85; V10 itself is Overleaf commit 2f37b81.
The "attached list" mentioned in the message was not received, so the figure fixes that only that list names are **not done**.

V10 at a glance: main text 20 pages, 7 figures; supplement 51 pages, 50 tables, 7 figures; abstract 198 words; no undefined references;
scripts/check_paper_numbers.py passes; the Overleaf package compiles on its own.

## 1. The main run. Done.

Plan: docs/plans/plan_v10_unscaled_recluster.md, commit 9769d9e, pushed before the run started. (The header of the plan says 2026-12-11; the
commit time, 2026-12-10 15:26 EST, is the correct record. The plan was not edited afterwards.)

336 seed-0 embeddings (14 methods with SEDR, 24 sections); 336 unscaled, 24 SEDR z-scored and 31 whole-brain R mclust fits, none failed.

| Clusterer | Unchanged: Spearman with benchmark order | Unchanged: rank of linear diffusion | z-scored: Spearman | z-scored: rank |
|---|---|---|---|---|
| Gaussian mixture | (benchmark) | 1 | 0.58 | 4 |
| k-means (50 starts) | 0.58 | 1 | 0.46 | 3 |
| R mclust | 0.35 | 8 | 0.34 | 8 |
| Leiden | 0.14 | 11 | -0.13 | 12 |

**Reading, by the rule fixed before the run.** All three unscaled correlations are below 0.8, so the clustering alone reorders methods.
The result does **not** support "the z-scoring explains most of the reordering":
- swapping only the clusterer gives 0.14 to 0.58;
- z-scoring only (same Gaussian mixture) gives 0.58, the same size as swapping to k-means;
- R mclust gives the same agreement with and without z-scoring (0.34 and 0.35).

The co-author's other reading holds: on z-scored input the clusterers agree with each other more (0.33 to 0.78 against -0.25 to 0.74), and
z-scoring lowers the PCA-based embeddings most. The wording "clustering and feature processing can change rankings" fits both findings.

**Caveats, stated in the paper**
- R mclust fits the same tied-covariance model as the benchmark; it differs in how the fit is started and regularised.
- Leiden missed K on 36 unscaled and 25 z-scored embeddings; 24 and 22 of them are AnisoST's. The k-means result does not depend on this.
- SEDR's embeddings had to be regenerated and did not reproduce exactly: within 0.01 ARI of the stored value on 21 of 24 sections, up to
  0.071 off on breast cancer, DLPFC 151509 and DLPFC 151670. SEDR's own R mclust failure was bypassed, not fixed; its benchmark results are unchanged.

## 2. Source tables and checks. Done.

| Item | Result |
|---|---|
| Sources for matched added-method and whole-brain values | New Supplementary Tables S34 (added methods) and S36 (whole brain, per section) |
| CellCharter 0.433 | Correct, and a coincidence of rounding: own 0.4325, matched 0.4327; all 9 runs differ between the two clusterings |
| S8 on 294 embeddings | Mean range 0.16 (all 336: 0.16), median 0.13. **Please confirm the reading**: 294 = embeddings with more than 2000 observations, the R mclust seed set |
| Without the development sections | Matched: 6 of 16 above zero (7 with all sections; SEDR becomes unresolved). Default: 9 of 16 (11; HiSTaR and NichePCA become unresolved) |
| numbers.tex | One definition per macro (17 superseded or repeated ones dropped) |

Typed numbers were replaced by computed macros. Two were corrected: learned methods change by up to **0.014** with z-scoring (typed: 0.013), and
CellCharter and STAGATE are within **0.013** (typed: 0.015). The DLPFC rank of linear diffusion under the other clusterings is now fourth to thirteenth (seven
clusterings, 14 methods); it was seventh to eleventh (four clusterings, 13 methods).

## 3. Wording. Done.

- Claim scoped in the title, abstract, Introduction, Results, Discussion, Table 2 and Limitations. New title: "Clustering and feature processing can change the
  accuracy and ranking of spatial domain identification methods".
- 0.018 against 0.023 in the abstract; "(up to ...)" was dropped from the abstract to stay within 200 words.
- "Baseline higher" is now "interval above zero" in text, tables and generators.
- BIC "within an annotation-centred window"; "documented benchmark settings" for the comparisons. "Published defaults" is kept in two places, both about running the
  official HiSTaR code with its own defaults.
- References in NAR style (nar.bst, included in the package).

## 4. Figures. Size and font done; the listed fixes are open.

- 172 mm wide (Figure 5 and S6: 171 mm; S4 and S7 are single-column), smallest text 8 pt (measured). Figure 2 is 148 mm tall, Figure 5 is 149 mm.
- Figure 3 is new: both arms, ranks, differences and per-dataset correlations.
- **Open:** "the figure fixes in the list" (list not received).

## 5. Admin. Open, needs the authors.

Author names and affiliations, corresponding email, CRediT, funding, confirmation of the AI-assistance statement, GitHub release URL and Zenodo DOI. The per-run labels
are ready in results/release/run_labels.npz; nothing has been released.
