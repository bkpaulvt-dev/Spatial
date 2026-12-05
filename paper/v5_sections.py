# Manuscript V5 (= SP-Ben-Main_v2): closes the remaining gaps of SP-Ben_V1_Revision_Plan.md found in the V4 audit.
# Numbers are macros \vf... from scripts/v5_numbers.py (results/paper_macros_v5.tex). Run from the repository root:
#   python paper/v5_sections.py
import re

p = "paper/main.tex"; t = open(p).read()
ps = "paper/supplementary.tex"; s = open(ps).read()


def rep(a, b, which="main"):
    global t, s
    if which == "main":
        assert t.count(a) == 1, "main NOT UNIQUE/FOUND: " + a[:90]
        t = t.replace(a, b, 1)
    else:
        assert s.count(a) == 1, "supp NOT UNIQUE/FOUND: " + a[:90]
        s = s.replace(a, b, 1)


# ---- preamble: V5 macros
rep(r"\input{../results/paper_macros_v3c.tex}", "\\input{../results/paper_macros_v3c.tex}\n\\input{../results/paper_macros_v5.tex}")

# ---- Figure 1 caption (the drawing now states the known-K condition in panels B and E)
rep(r"""The annotated number of domains $K$ is given to every method; the annotation itself is used only for scoring and in the specified
development and oracle analyses.""", r"""The annotated number of domains $K$ is given to every method (B); the annotation itself is used only for scoring (E) and in the
specified development and oracle analyses.""")

# ---- Methods, BayesSpace: the square-lattice setting is now reported as a sensitivity analysis
rep(r"""BayesSpace
was run on the Visium sections only: its square-lattice mode for other platforms was designed for larger spots and was not used on the Stereo-seq bin50 grid, and STARmap and MERFISH have no lattice.""",
    r"""In the main benchmark BayesSpace
was run on the Visium sections only: its square-lattice mode for other platforms was designed for larger spots, and STARmap and MERFISH have no lattice; that mode on the Stereo-seq bin50 grid is reported as a separate sensitivity analysis (Further checks (iv)).""")

# ---- Methods, clustering protocols: settings of every Gaussian mixture
rep(r"""(the mclust EEE model) from 20 random starts, keeping the fit with the highest log-likelihood (label-free). SpaGCN, BASS and
BayesSpace output no embedding and keep their own clustering under both protocols.""",
    r"""(the mclust EEE model) from 20 random starts, keeping the fit with the highest log-likelihood (label-free). SpaGCN, BASS and
BayesSpace output no embedding and keep their own clustering under both protocols. Every Gaussian mixture in this study (default, matched,
initialisation and crossed-seed fits) was fitted with scikit-learn 1.9.1 to the embedding as output by the method, without rescaling or a
further dimension reduction (20 dimensions for GraphST and BANKSY, 28 for DeepST, 30 for the three baselines, NichePCA, STAGATE and CCST, 32
for SEDR, 40 for HiSTaR, 50 for SpaceFlow and 64 for Spatial-MGCN), with a tied covariance matrix, $10^{-5}$ added to its diagonal
(covariance regularisation), each start initialised by one $k$-means run with the start's random seed, and EM stopped when the mean
log-likelihood changed by less than $10^{-3}$ or after 100 iterations. On the seed-0 embeddings of the crossed experiment (\vfGmmNEmb{}
embeddings), \vfGmmConv{} of \vfGmmNFits{} single-start fits converged before the iteration limit (median \vfGmmMedIter{} iterations,
maximum \vfGmmMaxIter), as did \vfGmmMatchedConv{} of \vfGmmNEmb{} matched (20-start) fits.""")

# ---- Methods, further checks (iv) and (v)
rep(r"""(iv) BayesSpace with its square-lattice platform setting on the Stereo-seq sections.""",
    r"""(iv) BayesSpace with its square-lattice platform setting (\texttt{platform = "ST"}, which also sets the package
default smoothing parameter $\gamma=2$ instead of 3; other settings as on Visium) on the three Stereo-seq sections with three seeds and the
30 GB cap of the second server, compared with the benchmark methods on the sections it completed (matched clustering where a method outputs
an embedding, its own clustering otherwise). (v) Spatial-MGCN rerun with seed 0 on the \mgcnLeakN{} sections of the label-selection comparison
and the breast cancer section, recording the ARI of the $k$-means clustering after each of its \vfMgNEpochs{} epochs (the adapter was not
changed; its call to the ARI function was logged).""")

# ---- Results, tissue subsection: BayesSpace square-lattice result before the Cavity sentence
rep(r"""Excluding the
MOSTA Cavity bins from scoring""", r"""BayesSpace, not run on Stereo-seq in the main benchmark, completed
\vfBsStSecOk{} of the \vfBsStSecAll{} Stereo-seq sections with its square-lattice setting (on \vfBsStFailSec{}, the largest section, every
seed exceeded the 30 GB cap); on those two sections its mean ARI was \vfBsStMean{}, rank \vfBsStRank{} of \vfBsStNMeth{} configurations
(\vfBsStBest{} \vfBsStBestV, linear diffusion \vfBsStLin; seed standard deviation \vfBsStSeedSD; Supplementary Table~\STbsst), so a lattice-based
Bayesian model was among the most accurate methods on this grid. Excluding the
MOSTA Cavity bins from scoring""")

open(p, "w").write(t); open(ps, "w").write(s); print("v5 part 1 applied")

# ---- part 2: supplement (labels S35, S36, Supplementary Figure S5) -------------------------------------------------------------
lab = "paper/supp_labels_v2.tex"; L = open(lab).read()
if "STbsst" not in L:
    L += "% added in V5\n\\newcommand{\\STbsst}{S35}\n\\newcommand{\\STmgcnep}{S36}\n\\newcommand{\\SFmgcn}{S5}\n"
    open(lab, "w").write(L)
s = open(ps).read()
rep(r"""\input{supp_labels_v2.tex}""", "\\input{supp_labels_v2.tex}\n\\input{../results/paper_macros_v5.tex}", "supp")
rep(r"""\input{../results/supp/v3_failures_summary.tex}
\end{table}
""", r"""\input{../results/supp/v3_failures_summary.tex}
\end{table}

\begin{table}[!htbp]\centering
\caption*{\textbf{Supplementary Table S35.} BayesSpace with its square-lattice platform setting (\texttt{platform = "ST"}, package default
$\gamma=2$; other settings as for Visium) on the Stereo-seq sections, against the benchmark methods on the same sections (mean ARI over seeds;
matched clustering where a method outputs an embedding, its own clustering otherwise). \vfBsStN{} of \vfBsStJobs{} jobs finished; on
\vfBsStFailSec{} all three seeds exceeded the 30 GB memory cap (peak at least \vfBsStFailPeak{} GB when stopped), so the comparison uses the
\vfBsStSecOk{} completed sections. Peak memory of the completed jobs up to \vfBsStPeak{} GB, median run time \vfBsStHours{} h on one thread.}
\small\input{../results/supp/v5_bayesspace_st.tex}
\end{table}

\begin{table}[!htbp]\centering
\caption*{\textbf{Supplementary Table S36.} Spatial-MGCN ARI by training epoch (seed 0; $k$-means with ten starts and the same seed at every
epoch, as in the released test scripts), on the \vfMgNSel{} sections of the label-selection comparison and the breast cancer section. Final:
the epoch used in the benchmark; label-selected: the maximum over epochs, which the released scripts report, with its epoch; SD: standard
deviation over the last 50 epochs. The rerun used the unchanged benchmark adapter and reproduced the stored final-epoch ARI on
\vfMgMatchFinal{} and the stored label-selected ARI on \vfMgMatchSel{} of \vfMgN{} sections. Every epoch: results/mgcn\_epochs/.}
\scriptsize\input{../results/supp/v5_mgcn_epochs.tex}
\end{table}
""", "supp")
rep(r"""\end{document}""", r"""\begin{figure}[H]\centering
\includegraphics[width=\linewidth]{nar_figS_mgcn_epochs.pdf}
\caption*{\textbf{Supplementary Figure S5.} Spatial-MGCN ARI after every training epoch (seed 0; one line per section; $k$-means with a fixed seed at
every epoch). Red: the label-selected epoch reported by the released test scripts; open circle: the final epoch used in the benchmark. Values in
Supplementary Table~S36.}
\end{figure}

\end{document}""", "supp")
open(ps, "w").write(s); print("v5 part 2 applied")

# ---- part 3: Spatial-MGCN per-epoch result, clean-environment check, Supplementary Table S36 caption detail ------------------------
t = open(p).read(); s = open(ps).read()
rep(r"""(\mgcnLeakStarmap{} on STARmap, where we applied the rule ourselves; Supplementary Table~\STepoch).""",
    r"""(\mgcnLeakStarmap{} on STARmap, where we applied the rule ourselves; Supplementary Table~\STepoch). Recording ARI after every epoch
(rerun with the unchanged adapter, which reproduced the stored final-epoch and label-selected ARI on all \vfMgN{} sections; Supplementary
Table~\STmgcnep{} and Supplementary Figure~\SFmgcn) showed that ARI mostly peaked early and then declined: the selected epoch was epoch 0,
the embedding of the untrained network, on two of the three STARmap sections (range \vfMgBestEpMinStarmap--\vfMgBestEpMaxStarmap), had a median of
\vfMgBestEpMerfish{} on MERFISH (\vfMgBestEpMinMerfish--\vfMgBestEpMaxMerfish) and \vfMgBestEpDlpfc{} on DLPFC
(\vfMgBestEpMinDlpfc--\vfMgBestEpMaxDlpfc) of \vfMgNEpochs{} epochs, and with the $k$-means seed fixed, ARI still varied between
neighbouring late epochs (standard deviation \vfMgEpSD{} over the last 50 epochs). The maximum over epochs therefore selects mostly early,
unconverged states and favourable clustering noise.""")
rep(r"""a
fresh environment built from the lock file reproduced the recorded ARI and regenerated the extension numbers and Figure 6
(\texttt{results/clean\_env\_check.txt}):""", r"""a
fresh environment built from the lock file reproduced the recorded ARI of linear diffusion and PCA exactly and regenerated from the archived
records the cluster-aware statistics and every number and table file of the manuscript byte for byte (one intermediate file, \texttt{results/mclust\_perturbations\_long.csv}, held the same rows in a different order)
and Figures 2, 4, 5 and 6 with the same numbers and labels (Figures 5 and 6 pixel-identical; Figures 2 and 4 differ only in glyph
rendering) (\texttt{results/clean\_env\_check\_v5.txt}):""")
rep(r"""epoch, as in the released test scripts), on the""", r"""epoch, as in the released test scripts; epoch 0 is the embedding of the untrained network, computed before the first update), on the""", "supp")
open(p, "w").write(t); open(ps, "w").write(s); print("v5 part 3 applied")
