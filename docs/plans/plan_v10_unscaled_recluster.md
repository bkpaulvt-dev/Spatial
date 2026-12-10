# Plan V10: re-clustering the unscaled embeddings (written 2026-12-11, before any V10 result)

**Why.** In V9 (Run 1) every seed-0 embedding was z-scored and cut to 20 principal components before k-means, Leiden and R mclust.
The co-author's reading of the V9 tables is that this rescaling explains most of the reordering: on z-scored input the four
clusterers agreed with each other more, and z-scoring lowered the PCA-based embeddings most. The main claim therefore needs an arm in
which only the clustering algorithm changes.

## Design

**Embeddings.**
- The same seed-0 embeddings as V9 Run 1: 312 embeddings of 13 methods on the 24 sections (results/v9_b1/embeddings.json).
- **SEDR added.** Its regenerated runs failed inside its own R mclust call (the mclust 6.1.3 dimnames error), after the embedding had
  been computed.
  - scripts/v10_sedr_embed.py runs the unchanged SEDR adapter (scripts/new_methods.py) and the same steps as scripts/bench_run.py:
    section loading, K, and the matched 20-start Gaussian mixture with the same seed.
  - Only SEDR's own mclust call is replaced by a stub, because its own clustering is not used here.
  - The SEDR fix for its own clustering is not applied: SEDR's benchmark results are unchanged.
  - Reproduction check: the matched ARI on each regenerated embedding is compared with the stored benchmark value. A section whose
    regenerated matched ARI differs from the stored value by more than 0.01 is reported, not dropped.
- Whole-brain MERFISH: the same 27 seed-0 embeddings as V9 (9 methods × 3 sections), as a secondary analysis.

**Input to the clusterers.** The stored embedding as float64, unchanged: no centring, no scaling and no PCA.

**Clusterers.** Same settings as V9, so that only the input changes:
- k-means: 50 starts, random_state 0;
- Leiden: 15-nearest-neighbour graph on the embedding (scanpy, random_state 0) and a resolution bisection on [0.005, 5], 40 steps,
  to reach K;
- R mclust: EEE with G = K.
  - Initialisation on all observations for the 24 sections.
  - Default initialisation with set.seed(1) for the whole-brain sections, as in V9 plan amendment 1.

The reference is the benchmark clustering: the 20-start Gaussian mixture on the same unscaled embedding (labels_matched).

**SEDR in the V9 arm.** SEDR's embeddings also get the V9 z-scored arm: the same z-scoring and 20 PCs, then the Gaussian mixture,
k-means 50, Leiden and R mclust. This makes the V9 arm complete with 14 methods.

## Outcomes

These are the same as in V9, for each clusterer, on the unscaled arm and on the z-scored arm with SEDR added:
1. the Spearman correlation between the method order (equal-weight mean ARI over the seven groups) and the benchmark order;
2. the Figure 4B-style verdicts of linear diffusion minus each method: hierarchical bootstrap over the 7 groups, 5000 resamples, 95%
   interval;
3. the rank of linear diffusion;
4. per dataset: the Spearman correlation and the rank of linear diffusion.

New outcomes:
5. for each clusterer, the Spearman correlation between its unscaled and its z-scored orders;
6. for each method, the change in mean ARI from z-scoring under each clusterer.

## Reading (fixed in advance)

- **Unscaled orders still differ.** If the unscaled Spearman correlations with the benchmark order stay below 0.8 for at least one
  clusterer, the clustering algorithm alone reorders methods, and the main claim stays "the clustering step changes rankings".
- **Unscaled orders agree.** If all unscaled correlations are at least 0.8, and linear diffusion's rank changes by at most 2, the
  reordering in V9 came mainly from feature processing. The main claim is then scoped to "clustering and feature processing can change
  rankings", and the text says which of the two did it.

Both arms are reported in either case.

## Not changed

No method code or setting is changed. Failed fits (for example, an R mclust error on a near-singular embedding) are recorded and
reported, not retried with other settings.

## Compute

- CPU, two heavy slots.
- SEDR embeddings take about 30 minutes.
- Python clusterers take under 1 hour.
- R mclust takes about 10–12 CPU hours, run as two workers.
