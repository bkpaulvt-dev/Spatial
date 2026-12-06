# Alternative text for the figures (manuscript V7; paste into the NAR submission system)

Taken from the "Alt text:" line of each figure legend in paper/main.tex (figure numbers of V7).

**Graphical abstract.** Schematic of the benchmark: spatial transcriptomics sections from four technologies are embedded by 16 methods, every embedding is clustered with the same Gaussian mixture, and accuracy and the variance of the clustering step are compared; a neighbourhood-smoothing baseline is among the most accurate methods on brain tissue but not on breast cancer or mouse embryo (points: equal-weight means of the brain datasets and of the two other datasets). *(Graphical abstract not yet redrawn for V7; this text describes the V6 drawing.)*

**Figure 1.** A five-column schematic from example tissue sections through the input graph and the three method families to the two clustering protocols and the evaluation; a strip shows the ARI of 20 random starts on one fixed embedding.

**Figure 2.** Three heat maps with methods in rows and datasets in columns; ranges over random starts are large for every method, R mclust seed ranges are large except on STARmap, and likelihood correlates with ARI only on the cortex datasets.

**Figure 3.** Five dumbbell plots, one per dataset, comparing each method's mean ARI with its default and with matched clustering, and a forest plot of the change per method; the protocol changes some methods by more than 0.1 ARI in either direction.

**Figure 4.** A heat map of mean ARI for 17 methods across five datasets, a forest plot of the ARI difference between linear diffusion and each method with 95\% bootstrap intervals, and bootstrap rank intervals in which BASS and linear diffusion most often rank first.

**Figure 5.** Two grids of tissue maps, one for a DLPFC section and one for a whole-brain MERFISH section, each starting with the annotation and followed by the domains of each method ordered by ARI.

**Figure 6.** Line plots of ARI against band repeats and block size for eight methods, a dot plot of the diffusion-minus-PCA difference per setting that is positive for wide bands and strongly negative for small blocks, and a table of single values for seven further methods.
