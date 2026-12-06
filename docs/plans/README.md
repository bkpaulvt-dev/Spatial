# Analysis plans

Each further analysis of the paper was planned in a file committed to this repository before the analysis was run. These plans were
written **after the main results were known** and were **not registered with a third party** (no OSF, AsPredicted or dated Zenodo deposit),
so they are not pre-registrations; git dates can be rewritten, and the dates below are given as recorded. The files were renamed in
manuscript V7 (December 2026) so that they no longer carry internal review labels; their content is unchanged except the first line.

| Analysis (paper section) | Plan file (now) | Original name | First commit of the plan | First result |
|---|---|---|---|---|
| Added data and methods: held-out whole-brain MERFISH (selection rule), osmFISH and BaristaSeq, six added methods | `docs/plans/plan_added_data_and_methods.md` with the section rule and label provenance in `configs/datasets_newdata.yaml` | `docs/NEWDATA_COMMAND.md` | 29a5d22, 2026-11-04 (config 2f70a71, 2026-11-04) | section-selection output ca2cfeb, 2026-11-04 12:32; first run records 8da5147, 2026-11-07 |
| Simulation of domain size | `docs/plans/plan_simulation.md` | `docs/PREREGISTERED_SIM.md` | c9222cf, 2026-11-04 11:35 | 39c1824, 2026-11-13 |
| Spatial-MGCN label-free stopping rules | `docs/plans/plan_mgcn_stopping_rules.md` | `docs/PREREGISTERED_A9.md` | e9b6f1e, 2026-11-04 19:07 | result files written 2026-11-12 (file time; the run records are not under version control) |
| Equal tuning budget for the training-free methods | `docs/plans/plan_equal_tuning.md` | `docs/PREREGISTERED_TUNING.md` | 4d288f4, 2026-11-20 00:38 | setting choice b47bc17, 2026-11-22; analysis 67bf9fb, 2026-11-23 |
| Crossed training and clustering seeds | `docs/plans/plan_crossed_seeds.md` | `docs/PREREGISTERED_CROSSED_SEED.md` | 964eb10, 2026-11-28 11:23 | da4625a, 2026-12-01 |

Commit hashes are those of this repository (`git log --diff-filter=A --follow -- <file>`). Deviations from a plan are reported in the plan
file itself (amendments) and in the paper.
