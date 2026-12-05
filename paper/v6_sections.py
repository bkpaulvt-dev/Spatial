# Manuscript V6 (= SP-Ben-Main_v3): plan item 3b, physical units for the real-tissue boundary and domain-size analysis.
# Numbers: \vx... from scripts/v6_numbers.py (results/paper_macros_v6.tex). Run from the repository root: python paper/v6_sections.py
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


rep(r"\input{../results/paper_macros_v5.tex}", "\\input{../results/paper_macros_v5.tex}\n\\input{../results/paper_macros_v6.tex}")

# Methods: further check (vi)
rep(r"""changed; its call to the ARI function was logged).""", r"""changed; its call to the ARI function was logged). (vi) The comparison of linear diffusion and PCA by distance to the nearest annotation
boundary and by domain size (Results) repeated in physical units where the coordinate unit is documented: Visium (100~\textmu m between spot
centres), Stereo-seq bin50 (25~\textmu m bins) and MERFISH (coordinates in micrometres); STARmap, whose coordinates have no documented unit,
is excluded. Distance to the nearest spot of another domain was binned at 100, 250 and 500~\textmu m, and the area of each annotated domain
(its number of spots times the convex-hull area of the section divided by its number of annotated spots) at 0.1, 0.5 and 2~mm$^2$; the bins
were set before this analysis was run.""")

# Results: replace the prevalence sentence and the conclusion of the boundary paragraph
rep(r"""Domain prevalence showed no
consistent pattern (\vcPrevSmall{} for domains with less than 5\% of the spots, in the \vcPrevSmallN{} groups that have them, against
\vcPrevLarge{} for domains above 20\%). The six-nearest-neighbour graph spans about one spot spacing on Visium (median \vcKnnVisium{}~\textmu m)
and two to three cell spacings on STARmap and MERFISH, and ten smoothing steps reach further. Smoothing therefore helps mainly in domain
interiors, which large layered domains have in abundance, rather than at boundaries.""",
r"""In physical units (Visium, MERFISH and Stereo-seq, \vxNGroups{} groups; Further checks (vi); Supplementary Table~\STboundphys) the
gain was \vxDOne{} within 100~\textmu m of a boundary, \vxDTwo{} at 100--250~\textmu m, \vxDThree{} at 250--500~\textmu m and \vxDFour{}
beyond 500~\textmu m. By the area of the annotated domain, however, the gain was largest for the smallest domains in each of the
\vxAMulti{} groups with domains in more than one size class (group means \vxAOne{} below 0.1~mm$^2$, in \vxAOneN{} groups, \vxATwo{} at
0.1--0.5~mm$^2$, \vxAThree{} at 0.5--2~mm$^2$ and \vxAFour{} above 2~mm$^2$), and it was negative for the largest domains of the breast
cancer section (\vxALargeBrca) and the Stereo-seq sections (\vxALargeStereo); domain prevalence, the share of the section's spots,
showed no consistent pattern (\vcPrevSmall{} for domains with less than 5\% of the spots, in the \vcPrevSmallN{} groups that have them,
against \vcPrevLarge{} for domains above 20\%). These are descriptive, and the size classes are unevenly filled across datasets. The
six-nearest-neighbour graph spans about one spot spacing on Visium (median \vcKnnVisium{}~\textmu m), about \vxKnnMerfish{}~\textmu m on
MERFISH and \vxKnnStereo{}~\textmu m on Stereo-seq, and ten smoothing steps reach further. Smoothing therefore helps mainly away from
boundaries; on these sections we found no sign that it does worse than PCA on small domains, so the effect of narrowing seen in the
simulation (below) did not appear as an effect of domain area on real tissue.""")

# Discussion: remove the unsupported "large domains" wording
rep(r"""The baseline is therefore a strong reference for tissues
with large, contiguous domains, not a generally best method.""", r"""The baseline is therefore a strong reference for layered tissues
with contiguous domains such as cortex, not a generally best method.""")
rep(r"""its gain over PCA was concentrated in domain interiors and small at boundaries; much of what a""",
    r"""its gain over PCA was concentrated away from domain boundaries, although it was not smaller for domains of small area; much of what a""")
rep(r"""Domains there may be smaller, interleaved and defined partly by
cell composition, so that a fixed amount of smoothing tuned on cortex blurs them;""", r"""Domains there may be interleaved and defined partly by
cell composition, so that a fixed amount of smoothing tuned on cortex blurs them (domain area alone does not explain it: in these sections
the gain over PCA was positive for the smallest domains and negative for the largest);""")

# Supplement: Table S37
L = open("paper/supp_labels_v2.tex").read()
if "STboundphys" not in L:
    open("paper/supp_labels_v2.tex", "w").write(L + "% added in V6\n\\newcommand{\\STboundphys}{S37}\n")
rep(r"""\input{../results/paper_macros_v5.tex}""", "\\input{../results/paper_macros_v5.tex}\n\\input{../results/paper_macros_v6.tex}", "supp")
rep(r"""\scriptsize\input{../results/supp/v5_mgcn_epochs.tex}
\end{table}
""", r"""\scriptsize\input{../results/supp/v5_mgcn_epochs.tex}
\end{table}

\begin{table}[!htbp]\centering
\caption*{\textbf{Supplementary Table S37.} Linear diffusion minus PCA in physical units: by distance to the nearest spot of another
annotated domain (\textmu m) and by the area of the spot's annotated domain (mm$^2$; number of spots of the domain times the convex-hull area
of the section divided by its number of annotated spots). Visium (100~\textmu m between spot centres), Stereo-seq bin50 (25~\textmu m) and
MERFISH (coordinates in micrometres); STARmap is excluded because its coordinate unit is not documented. Same runs and matching rule as
Supplementary Table S31 (accuracy under one-to-one Hungarian matching; seeds 0--2; per group and equal-weight group mean, with the number of
spots of seed 0); bins set before the analysis was run; descriptive.}
\resizebox{\linewidth}{!}{\input{../results/supp/v6_bound_physical.tex}}
\end{table}
""", "supp")
open(p, "w").write(t); open(ps, "w").write(s); print("v6 applied")
