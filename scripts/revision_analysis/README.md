# Revision-analysis scripts

These are the scripts that produced the tables and checks of the revision (`tables/`, `tables_with_supplier_ids/`,
`checks/`). They were run in the order given in `run_all_as_run.sh`, and are kept here as they
were run. That is why they contain absolute paths of the analysis machine (`UP` and `OUT` in `common.py`, `PATH` in `chk.py`,
the `sys.path.insert` lines, and a few input paths inside individual scripts). One line was corrected after the run: in
`b5_pose_metric.py` the label of receptor `4zjiA` is now `4ZJI-B` (it read `4ZJI-A`, but this receptor is chain B of 4ZJI);
the same cell of `tables_with_supplier_ids/T05f_pose_metric_worked_example.csv` was corrected.

## What re-runs from this repository

```bash
bash scripts/revision_analysis/run_revision_analysis_from_repo.sh [WORKDIR]
```

The helper copies the scripts to a work folder outside the repository, changes only the path strings named above, builds
the input tree the scripts expect from files of this repository (`inputs_revision_analysis/` and other folders), runs
the scripts marked "yes" or "partly" in the table, and compares every regenerated table with the shipped one by SHA-256.
Needed: Python with numpy, pandas, scipy and RDKit. Only `b4_six_binders.py` imports RDKit; the other scripts run with numpy,
pandas and scipy alone. `requirements-analysis.txt` lists the versions of the test environment (matplotlib, Pillow,
openpyxl and python-docx in it are used by scripts that are not run here). The helper stops at the start with a message
if one of the four packages is missing, and it ends with `RESULT: OK` and exit status 0 only if the eight scripts that
complete report no failed check and all 26 expected tables were regenerated and match the shipped ones (byte-identical; `T11a` within a 1e-10 numeric tolerance for cross-CPU floating-point stability);
a table that was not regenerated is listed as MISSING and counts as a failure.

Verification (8 December 2026). All 913 files of the repository at that time matched their SHA-256 values in a separate
copy, and the runs used only these files. In a fresh environment built from `requirements-analysis.txt` (Python 3.13.18,
numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, RDKit 2026.9.3) the helper took 30 to 35 seconds and **28 of 28 regenerated
tables were byte-identical to the shipped tables**. The 442 internal checks logged by the eight scripts that complete
(a1, b1, b2, b4, b7, b9, b11, b14) had no failure, and their log (item, value, independent recomputation, status) is
identical to the corresponding rows of `checks/CHECKS.csv`. In an environment with numpy, pandas and scipy only, `b4`
stops at its RDKit import and 23 of the 26 tables are regenerated; the helper lists the missing tables. With an input
file removed (three dependent tables listed as MISSING) or one shipped table changed by one byte (listed as DIFFERENT),
the helper ends with `RESULT: NOT OK` and exit status 1.

## Script by script

| script | what it does | runs from this repository? | tables written |
|---|---|---|---|
| `a1_reproduce_v3.py` | re-runs the V3 MM-GBSA family and the 23 sensitivity variants from the per-pose table and compares with the shipped results | yes (50 checks) | none (comparison printed) |
| `b1_variants_baselines.py` | sensitivity variants; baselines against the final top 200; property profile of the compared sets | yes (197) | T01, T01b (regenerated, not shipped), T02, T02b |
| `b2_components.py` | distributions and correlations of the axes; re-percentiled geometric score; descriptor overlap | yes (70) | T03a-c, T04a-c |
| `b3_24_compounds.py` | the 24 compounds whose protonation changed | partly: writes T06b, then stops at the step that needs library SMILES | T06, T06b, T06c (only T06b is regenerated) |
| `b4_six_binders.py` | the six reference inhibitors: preparation, docking, scores, exact and asymptotic p-values | yes (51) | T07a-c |
| `b5_pose_metric.py` | validates the cross-receptor pose-agreement metric against atom-mapped RMSD | no: needs the docked poses of all Tier-1 compounds (not distributed) | T05a, T05b, T05c, T05f |
| `b5b_pose_metric_effect.py` | effect of the pose metric on the selection | no: needs the caches written by b5 | T05d, T05e |
| `b6_scaffolds.py` | frameworks, random subsets, size-matched control, fingerprint similarity | no: needs library SMILES | T08a-d |
| `b7_charge.py` | robustness of the MM-GBSA correction across charge classes | yes (44) | T09a-d, T09f |
| `b8_flags_logp.py` | definitions and counts of CLEAN, CAUTION and HIGH_RISK; logP provenance | no: re-runs the flag rules on library SMILES | T10b-g |
| `b9_docking_regression.py` | docking-axis regression reproduced with the release implementation | yes (15) | T11a, T11b |
| `b10_table1.py` | which DataWarrior descriptors of Table 1 RDKit reproduces | no: needs library SMILES | T10h, T10i |
| `b11_docking_config.py` | docking protocol, receptor files and hashes, receptor superposition, cross-docking matrix | yes (10) | T12a-d |
| `b12_table_b1.py` | every number of Appendix Table B1 and of the Figure 6 structures recomputed | no: needs library SMILES and the manuscript text | T14 |
| `b13_reference_similarity.py` | do the geometric criteria favour compounds that resemble the references | no: needs library SMILES | T15a-c |
| `b14_gln413.py` | Gln413Ala approximation in 4ZJI-D, from the 300-compound test | yes (5) | T16a-c |
| `b15_top200_table.py` | the final 200 as tables, first-test panel suggestion | no: needs library SMILES and caches | T13a-d |
| `b16_flow_diagram.py` | recomputes every count of the workflow diagram (Figure 1) | no: needs T06 and the framework table written by b6 | none (figure; 44 checks in `checks/CHECKS.csv`) |
| `b17_figure5.py` | Figure 6 structures redrawn (called Figure 5 in the earlier draft and in the script name) | no: draws from library SMILES | none (figure) |
| `b19_fig6_caption_check.py` | checks the Figure 7 caption distances against the poses (Figure 6 in the earlier draft and in the script name) | no: needs the pose SDF | none |
| `b22_workbook.py` | builds the Excel workbooks from the tables | packaging, not re-run | none |
| `chk.py`, `common.py` | check logger and shared paths | helpers | |
| `vendor/` | `gbsa_core.py` (the V3 MM-GBSA family code, identical to `scripts/pipeline_history/V3_mmgbsa_consensus/gbsa_core.py`) and a copy of `03_assay_flags.py` (identical to the release script) | | |

`run_all_as_run.sh` is the file that ran the scripts, with its paths. The scripts named in it that are
not in this folder (`b18`, `b20`, `b21`, `b23`) build the status table of the revision requests, the replacement text for the
response letter and the assembled check log; they do not analyse data and are not part of the method.

## Inputs

`inputs_revision_analysis/INPUTS.csv` lists every input file of every script, with its original folder, size, SHA-256 and
status: copied unchanged to `inputs_revision_analysis/`, copied with the SMILES columns removed (`DERIVED_FILES.csv`),
already elsewhere in this repository, or not included (poses of library compounds, structure-derived caches written by b5,
b6, b8 and b10, and the manuscript text).

## Notes

- Several scripts read tables written by earlier scripts of the same run (for example T01 by b7 and b14, T07a by b13);
  those tables are in `tables/` and `tables_with_supplier_ids/`.
- a1 also writes two scratch files to `/tmp` (`a1_variant_repro.csv`, `a1_primary_fits.csv`).
- Library compounds appear in the tables by their library identifier (the catalog ID for the 1,024 released compounds, a pseudonym for the other 5,972). The pseudonym scheme for the 5,972 library entries outside the 1,024 released compounds is described once, in the top-level `README.md` ("Library identifiers and what is not included").
  No compound structure other than the 15 top-ranked
  compounds of Figure 6 and Table B1 is in this repository.
