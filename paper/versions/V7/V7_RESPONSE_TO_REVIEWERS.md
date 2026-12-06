# Manuscript V7 (SP-Ben-Main_v4 / SP-Ben-Supp_v4): status of every item of the 5 December to-do PDF

Written 2026-12-06. Honest tracker: "Done" means visible in the V7 text, tables or figures; anything else is marked as it is.
Part 1 is the large analyses (B1–B13). Part 2 lists the fixes applied after an independent item-by-item audit. Part 3 is that audit
(T, M, N, G, F, FS items and the final checklist). **Its statuses were taken before the Part 2 fixes.** Its figure and table numbers
are also from before the last renumbering: in the final V7 the maps figure is Figure 5 and the simulation is Figure 6, and the
supplementary numbers follow paper/supp_labels_v7.tex.

## Part 1. Large analyses (B items)

| ID | Item | Status | Notes |
|---|---|---|---|
| B1 | Recluster all 336 embeddings (k-means, Leiden to K, R mclust on all observations; z-score + 20 PCs) | **Not done (running)** | The seed-0 embeddings are being regenerated (273 jobs, 2 slots, about 2 days; 132 records written by 06:00 on 6 Dec). SEDR fails in its unmodified R mclust call on this server (23/23 so far), so SEDR will be missing; the mclust fix is not approved. The reclustering script is not written yet. |
| B2 | Depth test (downsampling) | Not done | The text says "Whether depth or tissue explains this was not tested." |
| B3 | Exact sign-flip tests, Holm, power, BayesSpace unresolved, one interval set | **Done** | scripts/v7_exact_tests.py; Methods, Results, Supplementary Table "paired effects" (one interval set, P and Holm P). Note: the computed MDE is 0.17 ARI, not the 0.07 suggested in the PDF; the groups needed for equivalence are 22–79, not 11–26. |
| B4 | (a) sets of 20 starts; (b) R mclust SD over 10 seeds; add SEDR and DeepST to the crossed design | Partial | (b) done (crossed-seed table and text). (a) not done. SEDR and DeepST were not added. |
| B5 | Added methods: collapsed outputs, scaling, matched clustering, Novae | Partial | Collapse check done (515 runs, 0 collapsed); SpatialPCA cluster balance reported. Scaling checks, matched clustering for the added methods and Novae fine-tuning not done (Limitations says so). |
| B6 | Harder simulation with a depth axis | Not done | The text frames the simulation as an illustration of a fixed smoothing scale. |
| B7 | BayesSpace on the simulation grid, or the reason | Partial | Real reason stated in Methods; LD 16th of 17 on the Stereo-seq sections added. Not run on the simulation grid. |
| B8 | Whole-brain MERFISH under matched clustering; hemisphere crop | Not done | Limitations states own clustering only. |
| B9 | Test the two stated reasons (cell-type labels; CCA on smoothed PCs) | Not done | Both sentences are marked as hypotheses. |
| B10 | Small items | Partial | BIC statement made plainly; Spatial-MGCN authors not contacted (needs the authors); supplementary source table for the listed main-text numbers not made. |
| B11 | Non-brain multi-patient data | Not done | Weeks of work. |
| B12 | More whole-brain animals | Not done | Weeks of work. |
| B13 | Tune deep methods | Not done | Text keeps "at published defaults". |

## Part 2. Fixes applied after the audit (these rows are now Done)

- Discussion contradicted the Results on the Cavity check: now "linear diffusion fell from rank 11 to 14 of 15".
- Figures cited out of order: the maps figure now precedes the simulation figure (Figure 5 = maps, Figure 6 = simulation).
- Supplementary Table "methods" said "Supplementary Note 5" for the code audit: now uses the note's macro.
- The brain-only sensitivity table is now cited in the Results.
- Cavity table printed internal method names: new v7_cavity.tex with display names.
- "BASS was ahead by −0.032": now "linear diffusion minus BASS −0.032, 95% interval …".
- S36/S37 caption no longer names results/v3_failures.csv; the "previous version of this manuscript" sentence was reworded.
- M14: GraphST and the others "exceeded the cap or were stopped by the free-memory guard" (main text, Limitations, Note 6).
- T46/T47/T85: BayesSpace is counted as unresolved: 7 of 16 favoured the baseline, 9 unresolved (new macros), and the Discussion matches.
- T77/F1-4: Servier Medical Art licence is CC BY 4.0.
- T78/F1-5: the Figure 1 legend says the HiSTaR 151669 example has one of the largest ranges and gives the mean range.
- T80/F3-1, F3-5: the maps legend says "nine of the 16 methods … (default clustering; the primary analysis uses matched clustering)".
- T9/T98: Data and Limitations say Stereo-seq is also left out of the no-method-drawn-labels analysis.
- T73: Note 7 says the released code applies random masking at inference and the deterministic variant of the port removes it.
- T107: citations are now sorted and compressed (natbib options passed before the class).
- Supplementary numbering was rerun after these citations (scripts/v7_renumber_supp.py is now idempotent).

Not applied, on purpose:
- M20: the Cavity Spearman stays at 0.74. The unrounded data give 0.736; 0.748 comes from rounded table values.
- The Figure S2 caption keeps "we did not investigate the cause", because this is true.
- Code-release paths (configs/, scripts/) in the Supplementary Notes are kept: they point readers to the release and are not review labels.

Still open in text (need data or author input): T19 (BANKSY settings), T26/T97 (methods that fix seeds internally), T31 (why HiSTaR),
T4 (design-comparison table), T37/T63/T65 (numbers not computed), T76 (contact the Spatial-MGCN authors), M12/M21 (figure fixes).
Needs the authors: names, affiliations, email, funding, CRediT, acknowledgements, release URL and DOI, and checks of the InSTability
and Novae references (taken from the PDF; Crossref and the publishers refused automated access).
Not possible here: Arial (not installed; Liberation Sans, metric-compatible, is used) and oup-plain.bst (unsrtnat with numbered round
citations is used).
Figures: the full redraw (palette across Figures 1–6, graphical abstract, 171.7 mm builds, S2/S4 at 600 dpi) is **not done**. Done:
the new Allen MERFISH panel (Figure 5B), the misassignment figure (Supplementary Figure S5; its DLPFC panel is the earlier rendering
in red, because the BASS and SpaGCN labels for 151673 are not on this server) and the highlight colour of the Spatial-MGCN epoch figure (Supplementary Figure S6).

## Part 3. Independent audit (before the Part 2 fixes)

### Main table

| ID | Item (≤12 words) | Status | Evidence |
|---|---|---|---|
| T1 | "Several methods (for example …)" | Done | main:66–67 "Several methods (for example GraphST, STAGATE and SEDR)" |
| T2 | "Simple and fast pipelines" with NichePCA/GraphBG described | Done | main:72–73 |
| T3 | Gap sentence crediting Kang et al. and InSTability | Done | main:73–77 |
| T4 | Novelty paragraph versus earlier benchmarks, comparison table | Partial | main:79–81 paragraph added; no Supplementary design-comparison table |
| T5 | Reorder three axes, clustering step first | Done | main:83–88 Robustness of clustering step, then Accuracy, Reproducibility |
| T6 | New Introduction findings sentence | Done | main:88–94 new wording; "among the most accurate on brain" gone |
| T7 | DLPFC labels: drawn by hand, donor is unit | Done | main:121–124 |
| T8 | STARmap: no L4, annotated by BASS authors | Done | main:125–127 |
| T9 | Both annotations BASS-drawn; analysis without both | Partial | main:130–131; but S18 also drops Stereo-seq, no STARmap+MERFISH-only analysis |
| T10 | MERFISH eight structures named | Done | main:129–130 "(V3, BST, fx, MPA, MPN, PV, PVH, PVT)" |
| T11 | Breast: 20 H&E patches of four classes | Done | main:133–135 |
| T12 | Stereo-seq: spatially constrained Leiden annotation | Done | main:137–139 |
| T13 | "All shared settings were fixed before…" | Done | main:139; supp:22 (Note 1) |
| T14 | Seurat v3 HVG citation | Done | main:145 \citep{stuart2019seurat} |
| T15 | "Eleven methods…"; HiSTaR/CCST re-implemented, check status | Done | main:154–156 |
| T16 | CPU-only selection rule noted as limit | Done | main:153–154 |
| T17 | HiSTaR "PyTorch re-implementation of the released code" | Done | main:163 |
| T18 | Spatial-MGCN epoch rule wording | Done | main:168–170 final epoch label-free; three stopping rules reported separately |
| T19 | BANKSY neighbours/λ settings per authors' documentation | Not done | main:171–173 "18 neighbours on every dataset… λ=0.2, its setting for cell typing" |
| T20 | NichePCA "tested by its authors on single-cell data only" | Not done | main:173 unchanged |
| T21 | BayesSpace Visium-only reason consistent with Stereo-seq run | Done | main:174–176 square-lattice run "reported as a separate analysis" |
| T23 | Display equations; define A and D | Done | main:177–182 |
| T24 | Stereo-seq graph rule (ties) | Partial | main:183 notes ties; how ties are handled not stated |
| T25 | Sensitivity "on every dataset" | Partial | main:190 "(sensitivity on DLPFC: …S1)" honest, but no all-dataset sensitivity |
| T26 | Name methods that fix seeds internally | Not done | main:192–195 unchanged |
| T27 | "reached or exceeded the cap" | Done | main:198–199 |
| T28 | Shorten GraphST wrapper story | Done | main:201–202; history moved to supp:28 |
| T31 | Reason HiSTaR chosen for reproduction | Not done | main:208–211 Neutrality paragraph gives no reason |
| T32 | Results with HiSTaR/BANKSY own clustering | Partial | main:219–220 HiSTaR R mclust reported; BANKSY Leiden not reported |
| T33 | Matched clustering input/scaling/start method | Done | main:222–233 "without rescaling…", dims, k-means starts |
| T34 | Main comparison under other fixed clusterers | Partial | main:225–226 k-means on 7 sections only (B1) |
| T35 | Leiden citation and K rule per method | Partial | main:220–221 Leiden cited, K rule deferred to S3; S3 SpaceFlow "Leiden at a fixed resolution" |
| T36 | ARI reference annotation wording | Done | main:241–242 |
| T37 | NMI citation; top-5 places kept | Partial | main:242 \citep{strehl2002nmi}; "[X] of top 5" not added |
| T38 | Post hoc reference bias direction; BASS-reference table | Partial | main:250–251 direction stated; no BASS-reference table |
| T39 | Hierarchical bootstrap citation | Done | main:252 \citep{saravanan2020hbootstrap} |
| T40 | Exact sign-flip test with Holm | Done | main:253–256 |
| T41 | Equivalence margin reason; 11–26 groups | Done | main:256–259 (now 22–79 groups from macros) |
| T42 | Replace Bonferroni with Holm sign-flip | Done | main:454–456; Bonferroni only as supplement check (supp:34) |
| T43 | Weighting sentence, 43%, equal-weight, no-DLPFC | Done | main:248–249 |
| T44 | Wilcoxon citation, Holm over 14 methods | Done | main:261–262 |
| T45 | Move baseline subsection after clustering subsections | Done | main:342–435 order |
| T46 | "7 of 16 comparators" | Partial | main:450–452 still 8 of 16; BayesSpace flagged "unresolved" next sentence |
| T47 | Baseline-ahead list without BayesSpace | Partial | main:451–452 BayesSpace still in list, then called unresolved |
| T48 | Holm exact-test result and detectable size | Done | main:454–458 |
| T49 | BASS 49% vs LD 32%; reversal in runner | Done | main:467–470 (proportions, reversal with numbers) |
| T50 | One leave-out story incl. DLPFC | Done | main:461–465 |
| T51 | Equal dataset weight: BASS ahead by ~0.03 | Partial | main:466 "BASS was ahead by −0.032" (sign reads wrong) |
| T52 | Heading "depends on the dataset" (merged) | Done | main:435 merged heading |
| T53 | Counts per observation; downsampling result | Partial | main:446–448 counts given; "Whether depth or tissue explains this was not tested" (B2) |
| T54 | "10 of 14 within 0.18–0.21" | Done | rendered "10 of 14 between 0.18 and 0.21" |
| T55 | Leave out BASS-drawn and clustering labels | Done | main:473–475 |
| T57 | AnisoST reason as possible | Done | main:527–528 "A possible reason… may block" |
| T59 | K±1 absolute vs worse direction | Done | main:693–694 |
| T60 | ICL or stability K result | Partial | main:695–698 BIC only; plain statement "needs the annotated K" (B10) |
| T61 | Linear diffusion largest R mclust seed range | Done | main:390–391 |
| T62 | Random-start subsection first | Done | main:342 |
| T63 | Mean two-start difference and SD over starts | Partial | main:345–346 SD 0.045 (crossed design); two-start difference not given |
| T64 | "0.09 for SpaceFlow and GraphST" | Done | main:346–347 |
| T65 | Best of 3 and 5 by ARI; reworded inflation | Partial | main:347–349 wording done; best of 3/5 by ARI absent |
| T66 | Cite mclust book | Done | main:386 \citep{scrucca2023mclustbook} |
| T67 | Heading "…other datasets" | Done | main:396 "Fit likelihood tracked ARI on cortex only" |
| T68 | Say which median | Done | main:399–401 "median of the per-method median" |
| T71 | MERFISH cell-type claim tested or hedged | Partial | main:402, 740 hedged ("may"); test not run (B9) |
| T73 | Masking bug: released code or port | Partial | supp:40 now "mean"; still does not say whose bug |
| T75 | STARmap/MERFISH rule applied by us; 20-section mean | Done | main:660–662 |
| T76 | Commit, lines, Supp Note, authors' reply | Partial | main:656 commit+lines; no dedicated Note; authors' reply needs author |
| T77 | Per-icon credit and licence | Partial | main:111–112 per icon, but Servier still "CC BY 3.0" |
| T78 | "(one of the largest ranges)" in Fig 1 legend | Not done | main:109 unchanged |
| T79 | Legend "small dark triangles" matches | Done | main:497–498 |
| T80 | Maps figure title/caption agree; "not the primary analysis" | Partial | main:600–602 default clustering named; "not the primary analysis" missing |
| T82 | Figure legend "median over sections" | Done | main:362–363 |
| T84 | "Alt text:" under every legend | Done | main:113, 364, 430, 504, 553, 610 |
| T85 | Discussion "7 of 16… intervals included zero" | Partial | main:713–714 "8 of 16 (one of them, BayesSpace, only just)" |
| T87 | Discussion smoothing paragraph, low-pass refs | Done | main:728–732 |
| T88 | Remove "We did not test why" | Done | not found by grep |
| T89 | Stereo-seq annotation is spatial clustering; Cavity low counts | Done | main:734–735 (but see new issue: rank claim) |
| T90 | Tissue, technology and counts change together | Done | main:738 |
| T91 | MERFISH cell-type: result or "may" | Done | main:740–741 keeps "may" (allowed option) |
| T92 | Agree with benchmarks; Kang/InSTability contribution | Done | main:742–745 |
| T93 | Power sentence | Done | main:745–747 |
| T94 | Recommendations as numbered checklist box | Done | main:749–770 Table 2 |
| T95 | (5) "run time and memory" | Done | main:762 item 6 |
| T96 | (7) "on annotated benchmark data" | Done | main:764 item 8 |
| T97 | Limitations: which methods fix seeds internally | Not done | main:779 unchanged |
| T98 | STARmap/MERFISH drawn by BASS authors; table without them | Partial | main:798–800; S18 also drops Stereo-seq |
| T99 | MOSTA annotation wording in Limitations | Done | main:800–801 |
| T102 | Published defaults; equal-tuning result | Done | main:773–775 |
| T103 | Remove "HiCAST" and code path | Done | main:841; S3 HiSTaR row "code path in the release" |
| T105 | Blank template fields | Partial | doi blank, pp. 1–16 now true; "COMPUTATIONAL BIOLOGY" still twice on p1 |
| T107 | Round, sorted, compressed citations | Partial | round done; PDF shows "(14, 17, 15, 18, 19)", "(4, 5, 6)" |
| T108 | BASS C = cell types, R = domains | Done | supp:25; methods.tex BASS row |
| T109 | BayesSpace input PCs | Done | supp:25 "15 principal components"; methods.tex |
| T110 | S8 (now S18) provenance caption | Done | supp:127 |
| T111 | CCST seeds on Stereo-seq | Done | seeds.tex "1/1/1/3/2--3" |
| T112 | S13 (now S9) vs Fig 4B (now 2B) denominator note | Done | main:359–360 caption footnote |
| T113 | S17 (now S7) caption vs Methods | Done | main:266; supp:72 |
| T114 | CPU time 4 to 5, up to 6 | Done | supp:28 |
| T115 | GraphST wrapper history to Supp Note | Done | supp:28 |
| T116 | Supp numbering by first citation; Note 2 cited | Partial | supp_labels_v7 in order; Note 2 cited (main:161); Table S37 never cited |
| N-G1 | One meaning per colour across figures | Not done | Figs 1,2,4,5 unchanged; fig1 script DOM reuses family hex |
| N-G2 | Fig 1 caption list of family-colour figures | Done | main:106–107 refs to Figs 1, 3, 4, 5 |
| N-G3 | Build figures at 171.7 mm, natural size | Partial | only make_fig_allen_maps_v7.py at 171.7 mm; make_figures_nar.py WIDTH = 17.5 cm |
| N-G4 | "Extensions" figure (forest, MERFISH dots, Table 1) | Not done | no such figure |
| N-G5 | Cite Fig 5A–E, 3C/D; order of citation | Partial | main:412–414 A–E and F cited; but Fig 6 first cited (main:485) before Fig 5 (main:530) |
| N-G6 | Caption text size 6.0 pt | Not verified | font size of class captions not checked |
| N3-1 | Figure 3 (now 6) caption | Done | main:600–611 |
| N3-2 | Split figure; fits page | Done | misassignment maps moved to Fig S5; main p11 render fits |
| N3-3 | CCF palette (Tol muted) and direct labels | Partial | make_fig_allen_maps_v7.py:27–28 palette; no region labels on map |
| N3-4 | Add MENDER, CellCharter; "ranked fifth" in caption | Done | main:605–606 |
| N3-5 | CCF key 7 pt | Done | make_fig_allen_maps_v7.py:67 fontsize=7 (box size unverified) |
| N3-6 | Short row titles | Done | script line 69 "Allen MERFISH section ABCA1-085 (held out)"; A title cropped |
| N3-7 | Misassignment map titles "Method, %" | Done | script line 80; supp:268–284 |
| N3-8 | Panel letters on title baseline | Not verified | layout only visible at low resolution |
| N3-9 | One "Spot or cell" key | Partial | Fig S5 still has separate "Spot" and "Cell" keys |
| N5-1 | SEDR interval cut at axis | Partial | caption notes cut (main:429); script xlim unchanged |
| N5-2 | Duplicate "not shown" sentence | Done | main:428–429 once |
| N5-3 | F-only key | Not done | make_figures_nar.py:333–334 mixed "F: matched lower; filled…" |
| N6-1 | 6D colour heatmap | Not done | make_fig_simulation_v2.py:54 cmap="Greys" |
| N6-2 | 6D/6C text 7 pt | Not done | figure unchanged (12-03) |
| N6-3 | Bold panel letters | Not done | script line 59 letter inside title |
| N6-4 | 6C purple/brown, fill by interval | Partial | caption now explains brown (main:550); colours unchanged |
| N6-5 | PCA line in family colour | Not done | figure unchanged |
| N6-6 | Key next to A and B | Not done | figure unchanged |
| N6-7 | Move "Simulation design" text to caption | Not done | make_fig_simulation_v2.py:64 |
| N6-8 | x-axis titles | Not done | figure unchanged |
| N6-9 | 6C two-level axis | Not done | figure unchanged |
| N6-10 | 6D title/family bar | Not done | script line 59 "Deep and Bayesian methods, reduced design…" |
| N6-11 | Intervals hidden by dots | Partial | caption sentence added (main:551); dots not shrunk |
| N6-12 | Shared y, jitter | Not done | figure unchanged |
| N-T1 | Table 1 fits text width | Done | main:639–640 tabular* \textwidth; p12 render fits |
| N-T2 | "Linear diffusion − method" header | Done | main:644 |
| N-T3 | Bold excluding-zero cell; caption key | Done | main:635, 650 |
| N-T4 | "+0.000" → "0.000" | Not done | macro \vsGainNichepca = "$+$0.000" |
| N-S1 | S2/S4 resolution | Not done | fig3_sensitivity.png (10-28), fig4_boundary.png (11-04) unchanged |
| N-S2 | Supp figure text sizes/font | Not done | same files; S2 lottery render shows small DejaVu text |
| N-S3 | S4 both baselines in family colour | Not done | fig4_boundary.png unchanged |
| G3 | One meaning per colour (NPG family set) | Not done | only Allen map/Fig S5B recoloured |
| G4 | Arial in every figure incl. supplementary | Not done | supp figures unchanged (Arial unavailable; known) |
| G5 | Graphical abstract | Not done | only old nar_graphical_abstract.* (11-04); not redone (known) |
| G6 | Alt text under each legend | Done | six main captions (see T84) |
| G7 | Renumber figures, variance figure first | Done | fig:robust is Figure 2 (main:352) |
| F1-1 | "Official code with published settings" | Not done | make_fig1_pipeline_v2.py:196 unchanged |
| F1-2 | Bootstrap tree with 7 nodes | Not done | make_fig1_pipeline_v2.py:275 five child nodes |
| F1-3 | Separate domain palette in Fig 1 maps | Not done | make_fig1_pipeline_v2.py:22 DOM reuses family hex |
| F1-4 | Icon licences per icon | Partial | main:111–112 per icon; Servier still CC BY 3.0 |
| F1-5 | "one of the largest ranges" | Not done | main:109 |
| F1-6 | Axis on 20-start strip | Not done | figure unchanged |
| F1-7 | "(baselines use the top 30)" | Not done | make_fig1_pipeline_v2.py:164 |
| F1-8 | Same family names; mark SpaGCN | Partial | names now match Methods (script 174–187); SpaGCN mark not verified |
| F1-9 | "embryo, 3" overlap | Not done | figure unchanged |
| F1-10 | "(Supplementary)" for macro-F1, CHAOS, PAS | Not done | make_fig1_pipeline_v2.py:270 |
| F1-11 | Mouse icons size | Not done | figure unchanged |
| F1-12 | Empty space in B | Not done | figure unchanged |
| F1-13 | "R random seeds" icon | Not done | figure unchanged |
| F2-1 | "Stereo-seq" header break | Not done | nar_fig2_accuracy.pdf dated 12-03 (pre-list) |
| F2-2 | BASS triangle clipped | Not done | figure unchanged |
| F2-3 | P(rank 1) labels STAGATE/SEDR | Not done | make_figures_nar.py:168 ">= 0.01" unrounded; S15 shows 0.01 |
| F2-4 | BayesSpace drawn open | Partial | caption: "drawn filled but is unresolved" (main:497); figure unchanged |
| F2-5 | Triangles on row line | Not done | figure unchanged |
| F2-6 | Caption vs legend triangles | Done | main:497–498 "Small dark triangles" |
| F2-7 | Row-order note (plain mean; B 7-group) | Partial | main:494 "ordered by the mean over datasets"; B weighting not contrasted |
| F2-8 | Colour bar under A | Not done | figure unchanged |
| F3-1 | Maps: default clustering, "not primary analysis" | Partial | main:600 "each method's default clustering"; phrase missing |
| F3-2 | Title vs caption same term | Done | panel A title cropped (main:596); caption "default clustering…standardised runner" |
| F3-3 | Colour-blind layer palette, no family colours | Not done | p11 render: layers in family blue/orange/green |
| F3-4 | Method names in misassignment maps | Done | supp:268–284 overlay titles |
| F3-5 | "nine of the 16 methods" | Not done | main:603 "nine methods spanning the accuracy range" |
| F3-6 | Move misassignment maps to supplement | Partial | moved to Fig S5; no variance visual |
| F4-1 | "median" in title and caption | Done | main:362–363 "in C the median" |
| F4-2 | SD next to range | Not done | figure unchanged |
| F4-3 | STARmap column greyed "n/a" | Partial | caption explains zeros (main:358–360); figure unchanged |
| F4-4 | MERFISH "10 of 14" vs 8 shown | Not done | main:401 "negative for 10 of 14"; figure 1-decimal |
| F4-5 | One denominator or footnote | Done | main:359–360 |
| F5-1 | Split mixed legend entry | Not done | make_figures_nar.py:334 |
| F5-3 | "wins" → "sections higher" | Partial | script:328 header "up"; caption explains groups |
| F5-4 | Cite Figure 5F (now 3F) | Done | main:412–414 |
| F5-5 | Grey connecting lines | Not done | figure unchanged |
| FS-1 | Supp figures by first citation; panel letters | Partial | order S1–S6 correct; S1 multi-panel without letters |
| FS-2 | S1 (now S2) blue best-likelihood | Not done | supp:247 "best-likelihood fit (blue)" |
| FS-3 | STARmap raw file-name ticks; Bregma label | Not done | supp p32 render: "20180417_BZ5_control" ticks |
| FS-4 | Add breast and Stereo-seq to S1 (now S2) | Partial | caption points to main Fig 2A; not added |
| FS-5 | S2 (now S1) AnisoST label, clustering, donor 1, HiSTaR line | Partial | supp:242 names AnisoST panel; rest unchanged |
| FS-6 | S3 legend for breast classes | Not done | supp:252 acknowledges repeats; no legend |
| FS-7 | Define boundary spots; exact p | Not done | supp:257 unchanged |
| M1 | Tuning claim "left linear diffusion first" | Done | abstract rewritten; main:615, 623–624 swap stated |
| M2 | Abstract ≤ 200 words | Done | 197 words (pdftotext count) |
| M3 | One interval for LD tuning gain | Done | main:620 and Table 1 use same \vsGainLin macros |
| M4 | 0.147 "averaged over the 20 sections" | Done | main:661–662 |
| M5 | Which likelihood–ARI median | Done | main:399–401; matches S8 per-method medians |
| M6 | One interval set for S13/S14 | Done | v7_paired.tex intervals identical to stats_rob.tex |
| M7 | Spatial-MGCN memory explanation | Done | main:674–675 "stopped by the server's memory guard at 5 to 21 GB" |
| M8 | K±1 "per section" | Done | main:693–694 |
| M9 | 1-start vs 20-start numbers with source | Done | main:379–382; S10 has "First start" column |
| M11 | "10 of 14" | Done | rendered "10 of 14 between 0.18 and 0.21" |
| M12 | Print STAGATE and SEDR P(best) | Not done | figure unchanged; script threshold unrounded |
| M13 | Fig 2B "All sections" denominator | Done | caption footnote main:359–360 |
| M14 | GraphST memory stop rule | Partial | main:704 names guard; main:199, main:780, supp:28 still "reached or exceeded/exceeded the cap" |
| M15 | "mean 0.487" | Done | supp:40 "(0.487, mean" |
| M16 | "of the original entries" | Done | main:440 |
| M17 | One count of added methods | Done | main:93, 559, 720 consistent (six run; five on every dataset; Novae apart) |
| M18 | S19 (now S21) seed 0 note | Done | supp:146 |
| M19 | Bonferroni count out of abstract | Done | main:36–46 |
| M20 | Cavity Spearman 0.75 | Not done | rendered "Spearman 0.74"; S19 values give 0.748 |
| M21 | Figure 2A (now 4A) rounding rule | Not done | nar_fig2_accuracy.pdf unchanged since 12-03 |
| M22 | CCST seeds in S11 (now S34) | Done | seeds.tex "1/1/1/3/2--3" |
| M23 | Baselines' runner clustering consistent | Done | main:266; supp:25, 72 |
| M24 | CPU time "4 to 5, up to 6" | Done | supp:28 |
| M25 | Group-level column in S14 (now S11) | Done | v7_gain.tex SpaceFlow "+0.005 (−0.049, +0.054)" |
| M26 | λ symbol in S28 (now S14) | Done | v7_paired.tex "BANKSY ($\lambda=0.2$)" |
| M27 | Page range | Done | header "pp. 1–16", PDF 16 pages |

### Redraw items (R-IDs; outside the requested ID forms, listed for completeness, not counted below)
R1-1 to R1-5, R2-1, R2-2, R2-4 to R2-8, R4-2 to R4-6, R5-1 to R5-5: Not done (Figures 1, 2, 3 (protocol), 4 (accuracy), 5 (simulation) not redrawn; known). R2-3: Partial (BayesSpace run on Stereo-seq, Supplementary Table S20, 2 of 3 sections; Figure 4A not updated).

### Final checklist boxes

| ID | Item (≤12 words) | Status | Evidence |
|---|---|---|---|
| CL-1 | Move source into Overleaf, keep its fixes | Not verified | Overleaf not accessible; its listed fixes are present in local main.tex |
| CL-2 | Abstract under 200 words | Done | 197 words |
| CL-3 | Tuning claim fixed (abstract, heading) | Done | main:615 heading |
| CL-4 | Figure 3 caption; split to fit page | Done | now Figure 6, main:594–613; fits p11 |
| CL-5 | Table 1 fits text width | Done | main:640 |
| CL-6 | "Pre-registered" removed; plan files renamed, hashes in release | Partial | no "pre-regist" anywhere; renaming/hash list in release not verifiable (needs author) |
| CL-7 | All BayesSpace sentences agree with Table S35 | Done | main:174–176, 301–303, 478–482 |
| CL-8 | Placeholders/TODO cleared; no review/server/version names | Partial | author TODOs (known); "COMPUTATIONAL BIOLOGY" twice; supp:230 "results/v3_failures.csv"; main:821 "previous version of this manuscript" |
| CL-9 | New title, findings sentence, Results reordered, variance figure first | Done | main:27–28, 88–94, 342; fig:robust = Fig 2 |
| CL-10 | "Among the most accurate on brain" replaced | Done | grep finds none |
| CL-11 | Label provenance in Data, S27, S8 | Done | main:121–139; v7_provenance.tex; supp:127 |
| CL-12 | Statistics wording (Holm, power, BayesSpace, margin, one interval set) | Done | main:253–259, 450–459; supp:107 |
| CL-13 | Crossed design led by learned-only numbers | Done | abstract; main:371–374 |
| CL-14 | Whole-brain MERFISH "four methods had higher means" | Done | main:580–582 |
| CL-15 | Untested reasons marked possible or tested (B9) | Partial | hedged (main:402, 527, 589, 740); Fig S2 caption still "we did not investigate the cause" |
| CL-16 | HiSTaR section shortened; Table S2 updated | Done | main:682–690; methods.tex HiSTaR row |
| CL-17 | One count of added methods | Done | see M17 |
| CL-18 | Earlier text changes still open | Partial | T19, T20, T26, T31, T78, T97 not done; several partial |
| CL-19 | Number mismatches M1–M27; source tables (B10) | Partial | M12, M20, M21 not done; M14 partial |
| CL-20 | B1–B13 analyses (13 boxes) | — | see B section |
| CL-21 | Top figure fixes 1–9; new problems; earlier items | Partial | fixes 1, 2 done; 3–9 not done |
| CL-22 | Graphical abstract; alt text | Partial | alt text done; graphical abstract not |
| CL-23 | Supp items by first citation; Note 2 cited | Partial | order correct; Table S37 uncited; S9/S10 float order in PDF |
| CL-24 | References added and fixed | Partial | all listed refs added; citations unsorted/uncompressed; osmFISH/BaristaSeq lack DOIs |

### New issues found during the audit (not in the to-do)
1. Discussion contradicts Results on the Cavity check: main:735 "changed the order of methods but not the position of the baseline", but main:477–478 (and S19) show linear diffusion fell from rank 11 to 14 of 15.
2. Figure citation order: Figure 6 is first cited at main:485 ("Example partitions are shown in Figure 6A"), before Figure 5 (first body citation main:530). NAR requires figures numbered in order of citation.
3. Stale hard-coded cross-reference: results/supp/methods.tex:16 (Table S3, Spatial-MGCN row) "Supplementary Note 5"; the audit note is now Note 6 (Note 5 is Statistics).
4. Supplementary Table S37 (brain-only sensitivity, supp:234–237) is never cited in the main text.
5. Supplementary Table S19 (results/supp/v3_cavity.tex) prints raw internal method names ("spagcn", "pca gmm", "banksy l0.2", "spatial mgcn").
6. main:466 "BASS was ahead by −0.032" (negative "ahead").
7. Supplementary Note text still has internal paths (configs/datasets.yaml, configs/methods.yaml, spatialbench/metrics.py, scripts/stats_cluster_aware.py, scripts/audit_leakage.py, docs/LEAKAGE_AUDIT.md, results/mgcn_epochs/).

### Summary of counts (ID rows of the main table: T, N, G, F, FS, M; 211 rows)

| Status | T (100) | N (37) | G (5) | F (36) | FS (7) | M (26) | Total (211) |
|---|---|---|---|---|---|---|---|
| Done | 68 | 11 | 2 | 6 | 0 | 22 | 109 |
| Partial | 26 | 7 | 0 | 8 | 3 | 1 | 45 |
| Not done | 6 | 17 | 3 | 22 | 4 | 3 | 55 |
| Needs author | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Not verified | 0 | 2 | 0 | 0 | 0 | 0 | 2 |

Author-dependent parts (counted as Partial, not Needs author): T76 (reply of the Spatial-MGCN authors), CL-6 (plan files listed with hashes in the release).
Checklist boxes CL-1 to CL-24: Done 13, Partial 9, Not verified 1, plus the B box (see B section).
Text items (T, M) are mostly done (90 of 126 Done). Figure items (F, FS, N figure items, G3–G5) are mostly open, consistent with the known state: no full redraw yet.

### Quick text-only fixes (≤ 15 min each)

1. M14 (GraphST memory) — main:198–199: "BASS, GraphST, NichePCA, Spatial-MGCN and DeepST reached or exceeded the cap" → "BASS, NichePCA, Spatial-MGCN and DeepST reached or exceeded the cap and GraphST was stopped by the memory guard (less than 0.8 GB of system memory left)". main:780 "Five methods reached or exceeded the 12 GB cap" → "Five methods reached the 12 GB cap or, for GraphST, the memory guard". supp:28 "The 17 jobs that exceeded the 12 GB cap" → "The 17 jobs stopped by the 12 GB cap or the memory guard".
2. M20 — main:477 / macro \vcCavRho: "Spearman 0.74" → "Spearman 0.75" (S19 values give 0.748; confirm against the unrounded value first).
3. New issue 1 — main:735: "excluding it changed the order of methods but not the position of the baseline" → "excluding it changed the order of methods, and linear diffusion fell from rank 11 to 14 of 15".
4. T46/T85/T47 — main:450–452: "the 95% interval of the difference was above zero for 8 of 16 comparators … One of these, BayesSpace, …" → "the 95% interval of the difference was above zero for 7 of 16 comparators (SEDR, DeepST, SpaceFlow, SpaGCN, PCA, CCST and Spatial-MGCN); BayesSpace, run on four groups only, was unresolved (lower limit +0.0005)". main:713: "higher mean ARI than 8 of 16 comparators (one of them, BayesSpace, only just)" → "higher mean ARI than 7 of 16 comparators (BayesSpace, on four groups, was unresolved)". You would need to update the "other 8 comparisons" count too.
5. T51 — main:466: "and BASS was ahead by \vtBassD{}" → "and BASS was ahead by 0.032 ARI (linear diffusion minus BASS \vtBassD)".
6. N-T4 — macro \vsGainNichepca "$+$0.000" → "0.000".
7. T77/F1-4 — main:111–112: "Servier Medical Art (CC BY 3.0)" → "Servier Medical Art (CC BY 4.0)" (check the licence of the version actually used).
8. T78/F1-5 — main:109: "one fixed HiSTaR embedding of DLPFC section 151669 refitted from 20 random starts" → "one fixed HiSTaR embedding of DLPFC section 151669 (one of the largest ranges; mean range \lotMean) refitted from 20 random starts".
9. T80/F3-1 — main:600: "(seed 0; each method's default clustering; …" → "(seed 0; each method's default clustering, not the primary analysis, which uses matched clustering; …".
10. F3-5 — main:603: "the manual annotation and nine methods spanning the accuracy range" → "the manual annotation and nine of the 16 methods spanning the accuracy range (not shown: SpaceFlow, DeepST, CCST, PCA, Spatial-MGCN, BayesSpace, AnisoST and BANKSY λ = 0.2)".
11. F4-4 — main:401: "(negative for \rhoNegMerfish{} of \lotNMethods{} methods)" → "(negative for 10 of 14 methods, two of them, linear diffusion and GraphST, within 0.05 of zero)".
12. F2-7 — main:494: "rows ordered by the mean over datasets" → "rows ordered by the plain mean over the five datasets (panel B uses the equal-weight mean of the seven groups)".
13. T9/T98 — main:131: "we therefore also report the main analysis with both datasets left out" → "we therefore also report the main analysis with both datasets, and the clustering-derived Stereo-seq labels, left out". main:799–800: "results without them are in Supplementary Table S18" → "results without them and without Stereo-seq are in Supplementary Table S18".
14. T73 — supp:40: "Fixing a bug that applies random masking at inference did not change accuracy" → "Removing the random masking that the released code applies at inference (a deterministic variant of our port) did not change accuracy". This follows the Table S3 HiSTaR row; confirm it.
15. T20 — main:173: "(a published training-free method: neighbour aggregation and PCA)" → "(a published training-free method: neighbour aggregation and PCA, tested by its authors on single-cell data only)". Check this against the NichePCA paper first.
16. New issue 3 — results/supp/methods.tex:16: "label use, Supplementary Note 5" → "label use, Supplementary Note~\SNaudit".
17. New issue 4 (T116) — cite Table S37, e.g. main:475 after "(Supplementary Table~\STstatsexpert)" add "; restricted to the brain datasets, Supplementary Table~\STstatsbrain". Or delete the table.
18. New issue 2 (citation order) — move the fig:maps figure environment (main:594–613) before the fig:sim environment (main:544–556), so that maps become Figure 5 and simulation Figure 6 (all \figref update automatically). Then change supp:292 "Figure~6A" / "Figure~6" to "Figure~5A" / "Figure~5".
19. Figure S2 caption (text-change item, CL-15) — supp:247: delete "we did not investigate the cause, and".
20. CL-8 — supp:230: "(results/v3\_failures.csv)" → "(per-job failure list)". main:821: drop "for the previous version of this manuscript," only if the reproduction check is re-run on V7. Otherwise keep it as an honest statement, written without the word "version", e.g. "in an earlier check, a fresh environment …".
21. T107 (preamble, 5 min) — add `\PassOptionsToPackage{numbers,round,sort&compress}{natbib}` as the first line, before `\documentclass`. `\setcitestyle` cannot switch on sort&compress, which is why the PDF shows "(14, 17, 15, 18, 19)". Rebuild and check that the class accepts the option.
22. New issue 5 — results/supp/v3_cavity.tex: replace the raw names ("spagcn", "pca gmm", "banksy l0.2", "spatial mgcn", …) with the display names used in the other tables.
