# V4 part 2b: crossed training-seed x clustering-seed experiment and MOSTA Cavity sensitivity (macros \vc... from scripts/v3_part2_numbers.py).
p = "paper/main.tex"; t = open(p).read()


def rep(a, b):
    global t
    assert a in t, "NOT FOUND: " + a[:90]
    t = t.replace(a, b, 1)


# Methods: crossed-seed and Cavity designs, in the extensions subsection
rep(r"""\textbf{Further checks.} (i) Spatial-MGCN""", r"""\textbf{Crossed training and clustering seeds.} On seven sections (one per DLPFC donor, STARmap BZ9, MERFISH Bregma $-0.14$, breast
cancer and Stereo-seq E9.5 E1S1) we trained nine methods with five seeds each (linear diffusion, AnisoST, PCA, BANKSY $\lambda=0.8$, NichePCA,
HiSTaR, GraphST, STAGATE and SpaceFlow; the others were excluded for cost or because they return no embedding), saved every embedding, and
clustered each with 20 single-start tied Gaussian mixtures and 20 single-start $k$-means fits (k-means++ seeding) without rescaling. For each
section and method we report the standard deviation of ARI over starts within an embedding (averaged over seeds) and the standard deviation over
seeds of the restart-averaged ARI, corrected for finite restart sampling (variance minus mean within-variance/20, truncated at zero). For the
training-free methods the only source of seed variation is the randomised PCA. Likelihood (or inertia) selection was evaluated over the first 1,
3 and 20 of the same starts.

\textbf{MOSTA Cavity sensitivity.} The original methods were rerun with seed 0 and unchanged settings on the three Stereo-seq sections, and each
prediction was scored on all annotated bins and with the Cavity bins excluded from scoring only (prediction and graph unchanged).

\textbf{Further checks.} (i) Spatial-MGCN""")

# Results: crossed seeds, after the initialisation subsection (before the R mclust subsection)
rep(r"""\subsection{The default fit of R mclust depends on its random seed}""", r"""\subsection{Clustering starts varied more than training seeds}
In the crossed experiment (\vcJobsOk{} of \vcJobs{} training runs finished; Supplementary Table~\STcs), the repeated seeds reproduced the
benchmark exactly (\vcAgreeExact{} of \vcAgreeN{} runs identical). With the Gaussian mixture, the standard deviation of ARI over starts on a
fixed embedding was \vcWithinSDGmm{} on average over the seven groups (mean range \vcWithinRangeGmm), against \vcBetweenSDGmm{} between
training seeds, and the within-embedding variation was the larger for all \vcNMethodsGmm{} methods. For the four learned methods the two were
\vcWLearned{} and \vcBLearned; they were closest for SpaceFlow (\vcWSpaceflow{} and \vcBSpaceflow) and HiSTaR (\vcWHistar{} and
\vcBHistar), whereas for GraphST (\vcWGraphst{} and \vcBGraphst) and STAGATE (\vcWStagate{} and \vcBStagate) the clustering start dominated;
for the training-free methods the seed changes only the randomised PCA, and their between-seed variation was near zero. Keeping the most likely
of 20 starts rather than one changed mean ARI by \vcSelGainHistar{} for HiSTaR, \vcSelGainLin{} for linear diffusion and \vcSelGainPca{} for
PCA (\vcSelOneGmm, \vcSelThreeGmm{} and \vcSelTwentyGmm{} for 1, 3 and 20 starts over all methods). With $k$-means as a second clusterer, the
restart variation was smaller but persisted (standard deviation \vcWithinSDKmeans{} against \vcBetweenSDKmeans{} between seeds; mean range
\vcKmRangeMerfish--\vcKmRangeStarmap{} per dataset, above 0.03 in every dataset), whereas the order of methods did not persist on every dataset:
the Spearman correlation between the GMM and $k$-means orderings was \vcRhoStarmap{} on STARmap and \vcRhoMerfish{} on MERFISH but
\vcRhoDlpfc{} on DLPFC, \vcRhoBrca{} on breast cancer and \vcRhoStereo{} on Stereo-seq; GraphST, whose embedding is designed for an R mclust
mixture, fell from \vcGmmGraphst{} to \vcKmGraphst. On these seven sections, the random start of the clustering step therefore contributed more
variation than training, and the choice of clustering algorithm can reorder methods.

\subsection{The default fit of R mclust depends on its random seed}""")

# Cavity: in the tissue subsection, after the Stereo-seq memory sentence block -> attach to the provenance-restricted analysis paragraph
rep(r"""Restricting the comparison to the datasets whose annotation is not known to be derived from clustering""", r"""Excluding the
MOSTA Cavity bins from scoring (seed-0 reruns of the original methods, \vcCavN{} predictions; SEDR failed on these sections) raised ARI by
\vcCavMeanChange{} on average and changed the order of methods (Spearman \vcCavRho{} between the two orders; Supplementary Table~\STcavity);
linear diffusion rose from \vcCavLinAll{} to \vcCavLinNo{} but fell from rank \vcCavRankAll{} to \vcCavRankNo{} of \vcCavNMethods, so its
position on these sections is not explained by the low-count Cavity class. Restricting the comparison to the datasets whose annotation is not known to be derived from clustering""")

# Limitations: Cavity sentence
rep(r"""so this class may partly reflect low count depth.""", r"""so this class may partly reflect low count depth; excluding it from scoring changed the order of methods but did not improve the
position of linear diffusion (Supplementary Table~\STcavity).""")
rep(r"""The initialisation and R
mclust experiments use one seed-0 embedding per section and method and do not include training-seed variance.""", r"""The initialisation and R
mclust experiments use one seed-0 embedding per section and method; training-seed variance was measured in the crossed experiment on seven
sections and nine methods only.""")

# Discussion: crossed-seed sentence in the opening paragraph
rep(r"""single-start refits of the same Gaussian mixture spanned \lotMean{} ARI on
average and up to \lotMax.""", r"""single-start refits of the same Gaussian mixture spanned \lotMean{} ARI on
average and up to \lotMax, and in a crossed design on seven sections this restart variation exceeded the variation between training seeds for
every method tested, while the order of methods depended on the clustering algorithm on three of five datasets.""")
open(p, "w").write(t); print("part 2b applied")
