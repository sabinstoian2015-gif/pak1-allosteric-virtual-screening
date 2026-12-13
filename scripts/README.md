# Scripts

| folder | content |
|---|---|
| `as_run/` | the scripts of the Job 4 run (ligand preparation, docking, PLIP, receptor QC, redocking) and of the checks, as found; `INDEX.csv` lists every file; see its README |
| `pipeline_history/V2_protonation_consensus/` | build, check and viewer scripts of the V2 (protonation-aware) consensus table: ranking build, independent score check, re-derivation of inputs, comparison with V1, mutation tests of the checks, filter viewer, `pose_tools/` |
| `pipeline_history/V3_mmgbsa_consensus/` | the same for the V3 table (MM-GBSA as a fourth family): `build_v3.py`, `gbsa_core.py`, the independent verifier `verify_v3.py`, mutation tests, rebuild check, filter viewer. `build_v3.py` is read by `revision_analysis/a1` and `b1` for the variant definitions |
| `revision_analysis/` | scripts that produced the tables in `../tables/` and the logged checks in `../checks/`; `run_revision_analysis_from_repo.sh` re-runs those that can be re-run from this repository; see its README |
| `pgeo_and_robustness_tests/` | pose-geometry variants, ablations, six-binder statistics, pocket volume and cross-docking checks, with their result tables |
| `figure1_workflow_chart/` | Figure 1 (matplotlib), its checker, the layout files and the specification it is built from |

The release version of the scoring code (scripts 01 to 08, with pinned requirements) is in `../pak1-consensus-scoring/`; `../reproduce/` re-runs stages 1 and 2 from stored inputs.
Scripts in `as_run/`, `pipeline_history/` and `revision_analysis/` contain the absolute paths of the machines they ran on; the READMEs of `as_run/` and `revision_analysis/` say what was changed and how to re-run them.
