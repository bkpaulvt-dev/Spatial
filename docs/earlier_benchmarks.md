# Earlier spatial-domain benchmarks compared with this study: evidence for every cell of Supplementary Table S1, and reference checks

Prepared 2026-12-16, updated 2026-12-18 (see "Update of 18 December"). The table is `results/supp/comparison.tex`.

## How the papers were read

| Study | Source read | Access |
|---|---|---|
| Yuan et al. 2024, Nat Methods (`yuan2024benchmark`) | Abstract and back matter on nature.com; Supplementary Information PDF (Notes 1-13, Figs 1-51); Supplementary Tables 1-3 (xlsx); Peer Review File (PDF); released SDMBench scripts on GitHub | **Main text (Results/Methods) is paywalled and was not read.** The cells rest on the abstract, the supplement, the peer-review file and the released code. |
| Hu et al. 2024, Genome Biol (`hu2024gbbench`) | Full text from PMC (JATS XML) and Additional file 2 (supplementary PDF) | Full text |
| Kang et al. 2025, NAR (`nar2025bench`) | Full text from PMC (JATS XML); Supplementary Tables (xlsx) and Supplementary Figures (PDF) from the supplementary zip | Full text |
| Descoeudres et al. 2026, bioRxiv (`explanatory2026`) | bioRxiv v1 full-text HTML, read through a web-fetch tool in two parts (characters 0-100,000 and 100,000-165,768). Metadata from the bioRxiv API. Abstract from Semantic Scholar. | Full text, but bioRxiv rate-limited our server, so the PDF/XML could not be downloaded. The fetch tool returned short verbatim fragments (under 120 characters each), not the whole page. The quotes are as returned. A human check of Methods is advisable before submission. |
| Sun et al. 2026, Nat Methods (`sun2026saccelerator`) | Full text from PMC (PMC13541621, JATS XML) | Full text. The supplementary files were not searched. |
| Wu, Nguyen & Molloy 2026, bioRxiv (`wu2026instability`) | bioRxiv v1 full-text HTML, read through a web-fetch tool in two parts (0-100,000 and 100,000-172,830). Abstract from Semantic Scholar. GitHub README and `scripts/run_leiden.py` | Same caveat as Descoeudres et al. |

Column definitions: (1) number of methods; (2) sections and technologies; (3) training seeds, meaning whether methods were re-run with several random seeds and how many; (4) clustering algorithm swapped on fixed embeddings; (5) clustering start or seed varied on fixed embeddings; (6) clustering-seed variance compared with training-seed variance; (7) variance shares, meaning a decomposition of ARI variance into sources; (8) released code screened for label use (ground-truth labels used for epoch selection, hyperparameters, etc.).

## Compact table

| Study | (1) Methods | (2) Sections / technologies | (3) Training seeds | (4) Clustering algorithm swapped on fixed embeddings | (5) Clustering start/seed varied on fixed embeddings | (6) Clustering vs training-seed variance compared | (7) Variance shares | (8) Code screened for label use |
|---|---|---|---|---|---|---|---|---|
| Yuan et al. 2024 | 13 | 34 sections (7 datasets) / 7 technologies, plus 22 "challenging" data and 145 simulated | 10 repeated runs per method and section. **Uncertain** whether the seed changed: the released scripts reset the same seed in every repeat | No (**uncertain**, main text not read) | No (**uncertain**) | No (**uncertain**) | No (**uncertain**) | No (**uncertain**) |
| Hu et al. 2024 | 16 clustering methods (+5 alignment, 5 integration) | 33 annotated slices from 8 datasets / 5 technologies for ARI, plus 1 Slide-seq v2 slice judged visually | Yes: 20 runs per method and slice. Methods that fix their seed internally were not re-seeded. Explicit seed sweep 0-19 for CCST, ADEPT, STAGATE (and BayesSpace, BASS) on 12 DLPFC slices | No | No | No | No | No |
| Kang et al. 2025 | 19 | 30 real datasets / 6 technologies, plus 27 synthetic | No: single default seed per method (Supp. Table S4) | Yes: mclust, k-means, Louvain, Leiden (each with and without refinement) on the embeddings of 12 GNN methods | No | No | No | No |
| Descoeudres et al. 2026 (bioRxiv v1) | 26 | 63 sections / 6 technologies, plus >1,000 semi-synthetic | Not seeds: 12 input-order permutations on 12 Visium + 12 MERFISH sections, used because several methods fix their seed internally | Yes: k-means and mclust in an ablation of 6 neural-network methods on 12 DLPFC sections. **Uncertain** whether the same trained embedding was re-clustered | No | No | No (qualitative statement only; **borderline**) | No |
| Sun et al. 2026 (SACCELERATOR) | 22 | >170 samples from 15 datasets / 8 technologies named (osmFISH also in the dataset list) | Not reported. 1-5 parameter configurations per method (61 in total) | No | No | No | No | No |
| Wu, Nguyen & Molloy 2026 (InSTability, bioRxiv v1) | 7 | 18 samples / 3 technologies (Visium, Slide-seq, Visium HD) | Yes: 50 seeds per method and sample | Partly: SEDR re-run with mclust instead of Leiden, retrained for each seed (embedding not held fixed) | Partly: only the non-spatial Leiden/Louvain baselines (fixed PCA/KNN graph). STAGATE keeps a fixed clustering seed while the training seed varies; SEDR varies both together | No | No | No |
| This study | 22 (19 published, 3 baselines) | 24 / 4, plus three whole-brain MERFISH sections | 3 (one for four methods on three datasets); 5 in the crossed design | Yes: 14 methods, 4 clusterers on unchanged and z-scored embeddings | Yes: 14 methods with 20 starts and 10 R mclust seeds; 9 methods with 200 starts | Yes: 9 methods, 7 sections | Yes: 9 methods (crossed design) and 14 methods (re-clustering) | Yes: 14 repositories |

## Update of 18 December 2026

- **Yuan et al., sections and technologies: 34 + 22 / 7.** Supplementary Table 1 lists Data 1-34 (seven datasets) and Data 35-56: ST breast cancer (7), 10x Visium liver (13), ST pancreatic ductal adenocarcinoma (2). Supplementary Note 7: "we collected an additional 22 data from non-brain tissues with smaller, non-continuous tissue domains". Technologies over the 56 sections: 10x Visium, ST, Stereo-seq, BaristaSeq, MERFISH, osmFISH, STARmap (their list gives "STARmap*" as a separate label for one section). Data 57-87 are the 31-slice MERFISH dataset of Supplementary Note 9 (scalability); not counted. The main text (Results, Methods) is still not read: no open copy exists (OpenAlex: closed, no repository copy). **An author with journal access should read it.**
- **Kang et al., was the embedding held fixed? Not stated.** Methods: "We evaluate 12 GNN methods capable of generating embedded representations. Instead of using the default clustering algorithm in each GNN method, we applied four different clustering algorithms". Neither the Results, the caption of Supplementary Fig. S12 nor the released scripts (github.com/BMILAB/Benchmark_ST_analysis, read 2026-12-18; every method script trains the network and applies one clusterer, and no script runs the four-algorithm comparison) say whether one trained embedding was clustered four times. Table footnote added; Introduction sentence softened.
- **Sun et al. (SACCELERATOR), technologies: 9.** The Results name Visium, Visium HD, Slide-seqV2, Stereo-seq, Xenium, CosMx, STARmap PLUS and MERFISH; the Methods also describe the osmFISH somatosensory cortex dataset.
- **This study.** Limits now stated in the cells (methods, sections, starts and seeds per analysis).

## Evidence per cell

### Yuan et al. 2024, Nat Methods 21:712-722 (`yuan2024benchmark`)

URLs: article https://www.nature.com/articles/s41592-024-02215-8 ; Supplementary Information https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-024-02215-8/MediaObjects/41592_2024_2215_MOESM1_ESM.pdf ; Peer Review File https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-024-02215-8/MediaObjects/41592_2024_2215_MOESM3_ESM.pdf ; Supplementary Tables 1-3 https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-024-02215-8/MediaObjects/41592_2024_2215_MOESM4_ESM.xlsx ; code https://github.com/zhaofangyuan98/SDMBench

- **(1) Methods: 13.** Abstract: "Here we present a benchmark study of 13 computational methods on 34 SRT data (7 datasets)." The figures list 14 labels because SpaGCN appears with and without histology (SpaGCN(HE)).
- **(2) Sections/technologies: 34 / 7.** Supplementary Table 1 (Data 1-34): 10x Visium 12, Stereo-Seq 9, MERFISH 5, BaristaSeq 3, STARmap 3, osmFISH 1, STARmap* 1. The abstract also says: "On testing additional 22 challenging datasets ..." and "with 145 simulated data, we examined the robustness of these methods against four different factors".
- **(3) Training seeds: 10 repeats; uncertain whether the seed changed.**
  - Supplementary Fig. 4 caption (similar in Figs 5-7): "On each data, each method was repeated for 10 times. ... n=10 independent runs."
  - Released code, `SpatialClustering/SEDR_SequencingBased.py`: `#Run 10 repeated experiments` / `for i in range(10):` with `np.random.seed(0)` and `torch.manual_seed(0)` inside the loop.
  - `SpaGCN_SequencingBased.py`: `r_seed=t_seed=n_seed=100` inside the loop.
  - `BayesSpace_SequencingBased.R`: `set.seed(104)` before `spatialCluster` inside the loop.
  - `STAGATE_SequencingBased.py` calls `train_STAGATE(adata)`, whose default in the repository copy is `random_seed=0`.
  - So in the released scripts the repeats reuse the same seed (they would differ only through non-deterministic GPU or library behaviour).
  - Peer review, Reviewer 1, Comment 1.5: "The stability of the clustering results obtained by different runs, random seed or other universal hyper-parameters can be another perspective of robustness."
  - Response (Peer Review File p. 27): "we have included two additional robustness analyses in our revised manuscript, specifically examining the performance robustness against varying gene sub-sampling rate, and the performance robustness when introducing different levels of noise." I found no seed analysis on pp. 27-29. The rebuttal pages are scanned images; I did not read every page.
  - **Uncertain**: the main-text Methods were not accessible.
- **(4) Clustering algorithm swapped: No (uncertain).**
  - Supplementary Note 10 covers pre-processing gene selection (HVG/SVG/none) and post-processing (label refinement): "We further performed post-processing for the output of various methods as suggested in Ref1 (See Methods)."
  - Louvain and Leiden appear only as non-spatial baseline methods (Note 10, Note 12).
  - I found no swap of the clustering algorithm on fixed embeddings in the Supplementary Notes. Main text not read.
- **(5) Clustering seed on fixed embeddings: No (uncertain).** Not found in the supplement or the peer-review file.
- **(6) Clustering vs training variance: No (uncertain).** Not found.
- **(7) Variance shares: No (uncertain).** Supplementary Note 5, "Performance variance across datasets", discusses spread across datasets, not a decomposition.
- **(8) Code screened for label use: No (uncertain).** Not found.
  - Context: Supplementary Table 3 lists parameters set by "Search" (for example SEDR "parameter k in spatial graph | Search | 5-20, step:5" and PCs "15-200, step:5") and n_clusters "Set to the true number of clusters."
  - The search criterion is not stated in the material I could read.

### Hu et al. 2024, Genome Biol 25:212 (`hu2024gbbench`)

URLs: https://pmc.ncbi.nlm.nih.gov/articles/PMC11312151/ ; Additional file 2: https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-024-03361-0/MediaObjects/13059_2024_3361_MOESM2_ESM.pdf

- **(1) Methods: 16 clustering methods.** Background: "we systematically analyze and evaluate the performance of 16 state-of-the-art clustering methods, five alignment methods, and five integration methods".
- **(2) Sections/technologies: 33 / 5 (+1 Slide-seq v2 visual).**
  - Results > Performance comparison of 16 clustering methods: "average Adjusted Rand Index (ARI) for each method across 33 slices from eight ST datasets".
  - Results > ST datasets: "These datasets were produced by several ST protocols, including 10x Visium, ST, Slide-seq v2, Stereo-seq, STARmap, and MERFISH."
  - The Slide-seq v2 slice (MHPC) was judged visually. Results > Qualitative and quantitative benchmarking of a Slide-seq v2 dataset: "visual comparison with the ground truth was more effective than calculating ARIs".
  - The 33 ARI slices therefore span Visium, ST, Stereo-seq, STARmap and MERFISH.
- **(3) Training seeds: Yes, 20 runs.**
  - Methods > Domain identification performance across 33 ST slices: "Some deep learning-based methods and all statistical methods fix the seed to produce deterministic output, some deep learning-based methods do not fix the seed in the practice. To address the variances in performance, we computed the average ARI from 20 runs on each dataset".
  - Results > Random seed analysis: "To investigate the impact of random seeds ... we selected deep learning-based methods (CCST, ADEPT, and STAGATE) and statistical methods (BayesSpace and BASS) for additional analysis."
  - Additional file 2, Figs S4-S8: ARI-versus-seed plots with seeds 0-19 on the 12 DLPFC slices.
- **(4) Clustering algorithm swapped: No.** Not found.
  - mclust is used only to cluster the joint embeddings of integration methods. Results > Integration methods enhance domain identification through joint embedding: "we employed joint embeddings from each pair of slices in the MHypo and DLPFC datasets to perform clustering together using the clustering method mclust". This is one algorithm, not a swap.
  - The only input swap is PCA versus GLM-PCA (Additional file 2, Fig. S1).
- **(5) Clustering seed on fixed embeddings: No.** The seed sweeps change the whole pipeline. No separate clustering seed was found.
- **(6) Clustering vs training variance: No.** Not found.
- **(7) Variance shares: No.** The paper reports means, box plots and the ARI-versus-seed/loss scatter only.
- **(8) Code screened for label use: No.** Not found. The only related statement is Conclusions: "(2) Avoid overfitting: minimize excessive parameter tuning on well-studied datasets".

### Kang et al. 2025, Nucleic Acids Res 53:gkaf303 (`nar2025bench`)

URLs: https://pmc.ncbi.nlm.nih.gov/articles/PMC12000868/ ; supplementary zip `gkaf303_supplemental_files.zip` (Supplementary Tables.xlsx, Table S4)

- **(1) Methods: 19.** Abstract: "We comprehensively benchmarked 19 methods for detecting spatial domains and domain-specific SVGs from SRT data, using 30 real-world datasets covering six SRT technologies and 27 synthetic datasets."
- **(2) Sections/technologies: 30 / 6.** Materials and methods > Datasets: "involving data from six SRT technology platforms, including ST, 10X Visium, Slide-seqV2, STARmap, SeqFISH, and Stereo-seq".
- **(3) Training seeds: No (one default seed).**
  - No seed or repeat analysis was found in the main text.
  - "Stability" in this paper means consistency across the 12 DLPFC slices. Results: "Next, we assessed the robustness of different methods in spatial domain identification using 12 slices from the DLPFC dataset."
  - Methods: "Unless otherwise specified, we used the default parameter settings and preprocessing of all methods."
  - Supplementary Table 4 lists one default seed per method: GraphST "random_seed: Initialization seed. Default: 41."; STAGATE "random_seed: Random seed. Default: 0."; SpaceFlow "random_seed: Random seed for reproducibility. Default: 42."; STMGCN "seed: Random seed, default= 50."
- **(4) Clustering algorithm swapped: Yes (mclust, k-means, Louvain, Leiden).**
  - Methods > Assess the impact of the choice of clustering method, refinement, and hyperparameters: "We evaluate 12 GNN methods capable of generating embedded representations. Instead of using the default clustering algorithm in each GNN method, we applied four different clustering algorithms, including mclust (model-based clustering), K-means, Louvain, and Leiden."
  - Same section: "a total of eight configurations were generated, covering four clustering algorithms in default or refined mode."
  - Results: "the choice of clustering algorithm greatly impacts the performance of GraphST, DeepST, and SEDR, whereas it has a lesser effect on ConST and stLearn." (Supplementary Fig. S12)
- **(5) Clustering seed on fixed embeddings: No.** Not found.
- **(6) Clustering vs training variance: No.** Not found. The hyperparameter scan (epochs, embedding dimension, learning rate on slice 151673) varies settings, not seeds.
- **(7) Variance shares: No.** Not found.
- **(8) Code screened for label use: No.** Not found.
  - Context: "For algorithms that can directly input the number of spatial domains (e.g. GraphST and STMGCN), we set the number of clusters directly based on annotated categories of the data."

### Descoeudres et al. 2026, bioRxiv v1 (`explanatory2026`)

URL: https://www.biorxiv.org/content/10.64898/2026.03.12.710462v1.full (quotes as returned by the fetch tool; see access note above)

- **(1) Methods: 26.** Abstract: "an explanatory benchmark of 26 spatial domain detection methods across 63 tissue sections from six spatial transcriptomics technologies, supplemented by over 1,000 semi-synthetic datasets".
  - Note: the code repository README (https://github.com/canzarlab/spatial-domain-analysis-framework, updated Oct 2026) quotes a different abstract: "31 spatial domain detection methods across 94 tissue sections from eight spatial transcriptomics technologies, supplemented by over 930 semi-synthetic datasets".
  - The bioRxiv API lists only version 1 (posted 2026-03-16), so the table follows v1. A revised version may appear; re-check before submission.
- **(2) Sections/technologies: 63 / 6.** The six technologies are not listed by name in the text I could read (probably Table 1).
  - The text mentions Visium, MERFISH, osmFISH, STARmap, Slide-seq and ST, for example "ranging from 33 genes in osmFISH to full-transcriptome coverage in sequencing-based datasets".
  - **Uncertain**: the exact list was not verified.
- **(3) Training seeds: input permutations, not seed changes.**
  - Results > Stochastic effects on spatial domain identification: "several methods internally fix the random seed, leading to identical choices for the same input and thus concealing the algorithm's inherent stochasticity. To expose this hidden variability, we permute the order of cells in the input count matrix while preserving their expression values and spatial coordinates (Methods)."
  - Same section: "We perform 12 such input permutations for 12 slides each from the Visium-Maynard and MERFISH-Zhang datasets".
  - Methods > Evaluation of stochastic variability: "we perturbed the input order of the data in each repeated execution."
  - Finding: "stochastic variability across methods seems to be driven less by algorithmic design and more by pipeline decisions such as feature selection, regularization, and postprocessing". CCST had "a mean standard deviation in ARI below 0.003" and SpiceMix "a mean standard deviation of 0.088".
- **(4) Clustering algorithm swapped: Yes (k-means, mclust); uncertain whether embeddings were fixed.**
  - Methods > Modularization of neural-network-based methods: "For each resulting pipeline combination, we clustered the learned embeddings using k-means and [mclust,] as implemented in scikit-learn and R-mclust".
  - Six methods were modularized: STAGATE, SCAN-IT, SEDR, CCST, GraphST and SpaceFlow. They "ran the resulting combination of modules on the 12 Visium-Maynard samples".
  - Results: "performance of STAGATE, GraphST, and CCST was strongly dependent on the non-spatial clustering algorithm applied to the final embedding".
  - Fig. 5 caption: "For all best-performing combinations, clustering is performed using mclust."
  - **Uncertain**: the text does not say whether one trained embedding was clustered both ways or the network was retrained per combination.
- **(5) Clustering seed on fixed embeddings: No.** Not found.
- **(6) Clustering vs training variance: No.** Not found. The stochasticity analysis (permutations) and the ablation (component swaps) are separate.
- **(7) Variance shares: No (borderline).** The ablation text says: "these results indicate that preprocessing and the final clustering stage account for a substantial share of performance variation, whereas architectural differences between neural networks contribute comparatively little."
  - This is based on mean ARI changes per component swap (Fig. 5b: "the mean ARI change across all 12 Visium-Maynard samples").
  - No variance decomposition, ANOVA or mixed model was found in either part of the text.
- **(8) Code screened for label use: No.** Not found.
  - Methods > Method parameter settings: "We ran all methods using the default parameter settings recommended by the tool developers for the respective technology."
  - The "Usability evaluation" scores availability, maintenance and documentation, not label use.

### Sun et al. 2026, Nat Methods 23:1814-1826 (SACCELERATOR, `sun2026saccelerator`)

URL: https://pmc.ncbi.nlm.nih.gov/articles/PMC13541621/

- **(1) Methods: 22.** Results > An extensible framework for running and evaluating SAC methods: "The framework applied the 22 implemented methods (Supplementary Table 2) to these datasets, each with one to five parameter configurations (61 total combinations; Supplementary Table 3)."
  - The 22 include Leiden in Seurat and Scanpy. Methods > SAC methods: "we included the most prominent single-cell transcriptomics clustering algorithm, Leiden, as implemented in Seurat and Scanpy."
- **(2) Sections/technologies: >170 samples / 8 named technologies.** Same section: "SACCELERATOR currently includes data from over 170 tissue samples from 15 datasets, generated using the sequencing-based SRT technologies Visium, Visium HD, Slide-seqV2 and Stereo-seq as well as the imaging-based technologies Xenium, CosMx, STARmap PLUS and MERFISH".
  - The Methods dataset list also includes "osmFISH mouse brain somatosensory cortex dataset (osmfish_Ssp)".
- **(3) Training seeds: not reported.** The only mention of seeds is in Main: "Previous studies have compared SAC methods across various settings, including SRT technologies, tissues, simulated datasets, preprocessing and random seed initializations3,14-16". Refs 3 = Yuan 2024, 14 = Hu 2024, 15 = Cheng et al. 2023 Brief Bioinform, 16 = Liu et al. 2024 CSBJ.
  - The variability they study is across parameter configurations: "differences between parameter configurations can exceed those between different methods (Fig. 1e and Supplementary Fig. 3)".
  - Abstract "reproducibility" refers to inconsistent ARIs reported across studies (meta-analysis), not reruns.
- **(4) Clustering algorithm swapped: No.** Not found.
  - Methods > SAC methods: "we performed binary searches for the resolution values yielding the number of clusters defined in the GT annotation".
  - Consensus methods (LCA, K-modes, weighted) combine base clusterings. They do not re-cluster fixed embeddings.
- **(5) Clustering seed on fixed embeddings: No.** Not found.
- **(6) Clustering vs training variance: No.** Not found.
- **(7) Variance shares: No.** Not found. They compare configuration and method differences only qualitatively (Fig. 1e).
- **(8) Code screened for label use: No.** Not found.
  - They do discuss label circularity at the dataset level: "This methodological overlap probably explains why Leiden clustering implementations in Seurat and Scanpy achieved the highest mean ARI scores" (GT made by spatially constrained Leiden), and BASS on STARmap.

### Wu, Nguyen & Molloy 2026, bioRxiv v1 (InSTability, `wu2026instability`)

URLs: https://www.biorxiv.org/content/10.64898/2026.10.08.738042v1.full-text (quotes as returned by the fetch tool) ; https://github.com/molloy-lab/InSTability

- **(1) Methods: 7.** Abstract: "Applying InSTability to repeated runs of seven established methods (BayesSpace, GraphST, Leiden, Louvain, SEDR, STAGATE, and SpiceMix) on 18 benchmark samples".
- **(2) Sections/technologies: 18 / 3.** Results > Datasets: "DLPFC denotes a collection of 12 human dorsolateral prefrontal cortex Visium samples".
  - The remaining six: HBC (Visium), MB (Visium), "MBC denotes a mouse brain cerebellum Slide-seq sample", and CRC, COAD, OV (Visium HD).
- **(3) Training seeds: Yes, 50.**
  - "Clustering was repeated R = 50 times for each method–sample configuration, changing only the seed".
  - Per-method seeds in Methods: GraphST "initializing GraphST with seed 41+t"; STAGATE "training the STAGATE autoencoder with seed 2020 + t"; SEDR "initializing SEDR with seed 2023 + t"; BayesSpace "setting the seed to 149 + t"; SpiceMix "setting the numpy and pytorch seeds, both to t".
  - The repository example uses 20 runs: "By default, `InSTability` uses **20 clustering runs**, with random seeds 42 through 61."
- **(4) Clustering algorithm swapped: Partly, not on fixed embeddings.**
  - Results: "we re-ran SEDR substituting the Leiden backend with the mclust backend". Methods: "replacing steps (4) and (5) above with mclust given seed 2023 + t", so training is repeated per seed.
  - Finding: "mean ARI across the 12 DLPFC samples increased from 0.44 with the Leiden backend to 0.49 with mclust".
- **(5) Clustering seed on fixed embeddings: Partly.**
  - Leiden/Louvain baselines: "We then ran Leiden (or Louvain) 50 times on the KNN graph". The fetch tool reported the PCA seed fixed at 42 (paraphrase, not a verbatim quote). This matches `scripts/run_leiden.py`, where Leiden runs vary `random_state=seed`.
  - For deep methods the two seeds are not separated. STAGATE uses "clustering with Leiden given the tuned resolution parameter and seed 2020" (fixed) while the training seed varies. SEDR uses "clustering with Leiden given the tuned resolution parameter and seed 2023 + t" (varies with the training seed).
- **(6) Clustering vs training variance: No.** Not found in either part of the text.
- **(7) Variance shares: No.** Not found. They report per-spot instability scores, cross-run Jaccard, Pearson r/r^2 with ARI and "mean population variance" of expression.
- **(8) Code screened for label use: No.** Not found.
  - Methods: "We set the target number of clusters to match the number of reference domains."
  - Reference labels are used for evaluation only.

### This study

See the Methods and Supplementary Tables S14 to S19 of the manuscript.

## Cells that are uncertain

1. **Yuan et al., all of columns 3-8.** The main text (Results/Methods) is paywalled.
   - Column 3 rests on supplementary captions ("n=10 independent runs") and the released scripts, which reset the same seed in each repeat. Whether the published analysis varied seeds cannot be confirmed without the Methods.
   - Columns 4-8 are "not found" in the supplement and peer-review file only.
2. **Descoeudres et al., column 2.** The six technologies are not named in the text I could read.
3. **Descoeudres et al., column 4.** The preprint does not say whether the k-means/mclust swap re-clustered the same trained embedding.
4. **Descoeudres et al., column 7.** Their statement that preprocessing and clustering "account for a substantial share of performance variation" is qualitative, derived from mean ARI changes. I scored it "No".
5. **Descoeudres et al., version.** v1 numbers are used (26 methods, 63 sections, 6 technologies). The GitHub README quotes 31 / 94 / 8, so a revised preprint may supersede v1.
6. **Wu et al., column 5.** "Partly": the clustering seed is varied on a fixed graph only for Leiden/Louvain. The "PCA seed fixed at 42" detail is a paraphrase from the fetch tool, consistent with the repository code.
7. **Both bioRxiv preprints.** They were read through a fetch tool that returns short verbatim fragments (bioRxiv blocked direct download from this server). A human pass over the Methods is advisable.
8. **Sun et al., column 3.** "Not reported" is based on the full main text and Methods. The supplementary files were not searched.

## Part 2: reference checks (item 14)

### (a) "deep methods vary with the random seed \citep{hu2024gbbench}" (paper/main.tex lines 75-76)

**Verdict: supported.** Hu et al. 2024 report seed-dependent ARI for deep methods.

- Results > Random seed analysis (PMC11312151): "All six statistical methods, namely BASS, BayesSpace, DR.SC, PRECAST, SpatialPCA, and BANKSY, exhibited no variance as they set fixed seed for the initialization of parameters inside their functions. The remaining methods primarily relied on graph-based deep learning techniques, leading to potential variations in their predictions owing to random seeds. However, GraphST, ConGI, SpaGCN, and SpaceFlow also fixed their seeds to be identical for each run. In contrast, some deep learning-based methods do not adhere to this practice."
- Same section: "The plots of ARI versus loss value, ARI versus seed, and loss value versus seed for the three deep learning-based methods indicated that clustering performance, measured by ARI, was randomly associated with both the loss value and the selected seed ... (Additional file 2: Fig. S4-S6) ... these findings suggested that all three tools exhibited variance in ARI across various individual DLPFC slices".
- Fig. 2 legend: "The box plots illustrate the variability in the ARI on individual slices for certain tools since they do not use a fixed seed."
- Additional file 2, Figs S4-S6 (CCST, ADEPT, STAGATE): seeds 0-19 on the 12 DLPFC slices.

Nuance worth knowing: the same section reports that "A similar analysis on random seed, objective function value, and ARI for the statistical methods BayesSpace and BASS yielded the same result" (Figs S7-S8). So seed dependence is not specific to deep methods once an internally fixed seed is changed. Several deep methods (GraphST, ConGI, SpaGCN, SpaceFlow) hide it by fixing their seed.

The current sentence is correct as written. Optional, more precise rewording:

> "...that ARI changes with the random seed for deep methods, and for Bayesian methods once their fixed seed is changed \citep{hu2024gbbench}, and that many methods hide this by fixing the seed internally \citep{hu2024gbbench,explanatory2026}..."

`wu2026instability` (50 seeds per method) could be added as a second citation for seed dependence.

### (b) Descoeudres et al. 2026 record (`explanatory2026`)

**Verdict: correct; no change needed apart from the author truncation in (c).**

bioRxiv API (https://api.biorxiv.org/details/biorxiv/10.64898/2026.03.12.710462) returns:

- title: "An explanatory benchmark of spatial domain detection reveals key drivers of method performance"
- authors: "Descoeudres, A.; Prusina, T.; Schmidt, N.; Do, V. H.; Mages, S.; Klughammer, J.; Matijevic, D.; Canzar, S."
- date: 2026-03-16, version 1, server: bioRxiv
- DOI: 10.64898/2026.03.12.710462, published: NA

This matches the bib entry (all 8 authors in the same order, exact title, 2026, bioRxiv, same DOI). Semantic Scholar gives the same author list. The citing sentence ("preprocessing and clustering choices often matter more than architectural novelty") matches the abstract: "the choice of preprocessing and clustering often has a larger impact on performance than ar-chitectural novelty alone".

### (c) Author lists: first three, then et al.

- **How `paper/nar.bst` formats names** (FUNCTION format.names, lines 268-307):
  - Every name is printed as "Last, F." with no limit on count.
  - A final "others" is replaced: `t "others" = { " et al." * }`. With 3 names + others this gives "A, B, C, et al." (comma, then "et al.", not "and others").
  - So the simplest correct fix is in refs.bib: keep the first three authors and add `and others`.
- **Tested with tectonic + nar.bst** (`\nocite{*}`, all 55 entries) in `/mnt/disk/bikashkumar/SpatialBench/tmp/n5_lit/bibtest/t_trunc`. Rendered examples:
  - "Yuan, Z., Zhao, F., Lin, S., et al. (2024) Benchmarking spatial clustering ..."
  - "Descoeudres, A., Prusina, T., Schmidt, N., et al. (2026) An explanatory ..."
  - Entries with 1-3 authors print in full ("Wu, W., Nguyen, J. T., and Molloy, E. K.").
  - No BibTeX warnings.
- **Changes to `paper/refs.bib` (27 author fields; `git diff paper/refs.bib`):**
  - Truncated to first three + others (24): yu2025histar, hu2021spagcn, scrucca2016mclust, yuan2024benchmark, hu2024gbbench, nar2025bench, explanatory2026, nichepca2025, wang2024pearlst, ren2022spaceflow, li2022ccst, wang2023spatialmgcn, chen2022mosta, varrone2024cellcharter, liu2023precast, liu2022drsc, sun2026saccelerator, scrucca2023mclustbook, nnadi2026multiperspective, noman2026histology, wu2019sgc, blondel2008louvain, stuart2019seurat, pardo2022spatiallibd. Every change is visible in `git diff paper/refs.bib`.
  - Expanded from "First and others" to the real first three (Crossref, by DOI):
    - blampey2025novae → "Blampey, Quentin and Benkirane, Hakim and Bercovici, Nad{\`e}ge and others" (8 authors, 10.1038/s41592-025-02899-6)
    - codeluppi2018osmfish → "Codeluppi, Simone and Borm, Lars E. and Zeisel, Amit and others" (7 authors, 10.1038/s41592-018-0175-z)
    - sun2021baristaseq → "Sun, Yu-Chi and Chen, Xiaoyin and Fischer, Stephan and others" (7 authors, 10.1038/s41593-021-00842-4)
  - Entries that were already compliant were left alone (ten "first three + others" entries, and all entries with 1-3 authors).
- **Cross-check against Crossref.** The first three authors of every entry with a DOI agree with Crossref, with one exception:
  - do2026graphbg (3 authors, not truncated): Crossref has given "Thi Phuong", family "Lan Tran"; the bib has "Tran, Thi Phuong Lan", printed "Tran, T. P. L.".
  - Left unchanged, because Vietnamese name order is ambiguous. Worth confirming with the authors.
- **Side finding.** With nar.bst, natbib's `\citet{key}` prints "(author?) (n)", because the style writes plain `\bibitem{key}` without author/year. The LaTeX draft therefore writes "Yuan et al.~\citep{yuan2024benchmark}" instead of `\citet`.
