# Plan V11: sources of variation, pair swaps, number of starts, marker genes (written 2026-12-16, before any V11 result)

Source: the co-author's one-week plan (SpatialDomainBench_ONE_WEEK_PLAN.pdf, analyses N1 to N4). Existing records only, CPU only, no
new method runs. Every result is reported as it comes out, in either direction; the reading of each outcome is fixed below.

Groups: the seven groups of the paper (DLPFC donors 1, 2 and 3, STARmap, MERFISH, breast cancer, Stereo-seq). Where an analysis uses
more than one section per group, sections are averaged within the group and groups are weighted equally. Learned methods: the four of
the crossed design (HiSTaR, GraphST, STAGATE, SpaceFlow).

## Records

| Name | File | Content |
|---|---|---|
| crossed | results/cs_fits.csv | 9 methods x 7 sections (one per group) x 5 training seeds x 20 single starts, Gaussian mixture and k-means |
| starts200 | results/v9_b4a/starts.jsonl | the 63 seed-0 embeddings of the crossed design x 200 single starts of the Gaussian mixture (ARI, log-likelihood) |
| starts20 | results/clustering_lottery.jsonl | 336 seed-0 embeddings x 20 single starts |
| rseeds | results/mclust_seed_g*.csv (kind seed) | 336 seed-0 embeddings x 10 R mclust seeds (default initialisation) |
| recluster | V9 and V10 re-clustering records (scripts/v10_unscaled.py load()) | 336 seed-0 embeddings (14 methods x 24 sections) x 4 clusterers x 2 scalings |

## N1. Variance shares

**Model A (noise)**, on crossed, Gaussian mixture (k-means as a check):
ARI = section + method + method x section + training seed (within method and section) + start (residual), all random.
The design is balanced, so the components are estimated from the ANOVA mean squares (expected-mean-square equations; equal to REML
when no estimate is negative). A negative estimate is set to zero and reported. lme4 (lmer with the same formula) is used as a check
if it can be installed; if not, that is stated.
Shares: each component over the sum of method, method x section, seed and start (the section component is left out: dataset difficulty
is not the question). Computed for all 9 methods and for the 4 learned methods. Per-section shares (method, seed, start; fitted per
section) are shown as dots; with seven sections no interval is given and the text says the spread is wide.

**Model B (protocol)**, on recluster (2,688 values, one per section x method x clusterer x scaling; balanced, no replication):
ARI = section + method + clusterer + scaling + method x clusterer + method x scaling + method x section + residual.
Shares: the sums of squares of the balanced (orthogonal) ANOVA, each over the within-section sum of squares (total minus section).
"Protocol" = clusterer + scaling + method x clusterer + method x scaling. The residual holds clusterer x scaling, clusterer x section,
scaling x section and higher interactions. Intervals: 2,000 bootstrap resamples of the seven groups (sections move with their group),
95% percentile. Checks: (1) without Leiden; (2) the 4 learned methods; the text says whether the shares move by more than 5 points.

**Reading.** If the protocol share is at least half the method share ("same order"), it is the headline and leads the abstract.
If the method share is more than twice the protocol share, the text says so plainly, the headline becomes N2 and the noise comparison,
and the title keeps "can change".

## N2. Pairs of methods that swap order

For every section and pair of methods, the probability that the sign of their ARI difference differs between two repeats that differ in
one thing only. For a source with repeated values X (method 1) and Y (method 2), the two repeats use distinct draws (i != k, j != l):
P(swap) = P(X_i > Y_j and X_k < Y_l) + P(X_i < Y_j and X_k > Y_l); ties count as no swap.

| Source | Values per embedding | Records |
|---|---|---|
| single starts | 200 (crossed set) and 20 (all 336) | starts200, starts20 |
| best-of-20 picks | best-log-likelihood fit of 20 starts, 1,000 random sets drawn from the 200 | starts200 |
| R mclust seeds | 10 | rseeds (no variation where n <= 2000: counted as no swap) |
| training seeds | 5, each the best-log-likelihood fit of its 20 starts | crossed |
| other clusterer | benchmark mixture against each of the 7 others: share of pairs whose order differs | recluster |
| scaling | unchanged against z-scored, per clusterer: share of pairs whose order differs | recluster |

Reported: the equal-group mean over sections, for all pairs and for pairs whose benchmark gap (seed-0 matched ARI) is under 0.05; on the
crossed set (9 methods, 7 sections: every source, comparable with the training seeds) and on all 336 embeddings (every source except
training seeds).

**Reading.** If the single-start or R-seed swap rate is at least 80% of the training-seed rate, the text says that the order of close
methods is decided by the clustering step as much as by training. If it is below 80%, the text says so and the weight stays on N1.

## N3. Rank stability against the number of starts

On starts200, for n = 1, 3, 5, 10, 20, 50: 500 draws; in each draw, two disjoint random sets of n starts per embedding, the
best-log-likelihood fit of each set, and per section the Kendall correlation between the two orders of the 9 methods and whether the
first-ranked method is the same. Mean over draws, then over the seven sections. Reference: the same two quantities between two training
seeds (crossed, best of 20 per seed; all 10 seed pairs). Also for the 0.8 rule of V10: the Spearman correlation of the overall order
(equal-weight mean over the seven sections) between training seeds, all 10 pairs (this uses 9 methods, not the 14 of the re-clustering).

**Reading.** The smallest n whose mean Kendall correlation reaches the training-seed reference goes into Table 2 row 1 ("with n starts
the clustering step adds no more rank noise than the training seed"). If n = 50 does not reach it, the text says so and recommends
reporting the spread over starts.

## N4. Marker genes after two clusterings of one embedding

The 12 DLPFC sections; seed-0 embeddings of GraphST and STAGATE (the unchanged embeddings written for V10,
results/v10_recluster/csv_raw); R mclust EEE with G = K and set.seed(r), r = 1..10, as scripts/mclust_seed.R. The refit labels are kept.
The refit ARIs must equal the stored ones (results/mclust_seed_g*.csv) to 1e-6; if not, the difference is reported and the refits are
used.
Markers: counts normalised to 10,000 per spot and log1p; genes detected in at least 10 spots; scanpy rank_genes_groups (Wilcoxon),
top 50 genes per domain. For each pair of seeds (45 per embedding): domains matched by the Hungarian algorithm on the contingency
table, Jaccard overlap of the top-50 sets per matched domain, mean over domains. For each fit: the same overlap with the top-50 markers
of the manual layers (domains matched to layers). Related to the pair's absolute ARI difference: medians in the bins < 0.05, 0.05 to
0.1, > 0.1, and the Spearman correlation.

**Reading.** If the median overlap differs by less than 0.05 between the lowest and highest ARI-difference bins, the text says that ARI
differences of this size overstate the practical difference. Otherwise it says that the seed of the clustering step changes the genes a
user would report. InSTability is cited as the run-to-run analysis without a fixed embedding.

## Not changed

No method code or setting; no new embedding. Failures are reported, not retried with other settings.

## Compute

CPU. N1 to N3 take minutes. N4: 240 R mclust fits of 3,500 to 4,800 spots (default initialisation, seconds each) and 252 marker tests.
