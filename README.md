# PAK1 allosteric pocket: scripts, structures and tables

Code and data for the manuscript *Identification of novel putative allosteric PAK1 inhibitors by virtual screening*
(Scientia Pharmaceutica, manuscript 4727670). The ranking is an unvalidated prioritization procedure: it prioritizes 6,996
library compounds by how closely their predicted poses resemble the crystallographic poses of the dibenzodiazepine
(Novartis) allosteric pocket and selects 200 prioritized candidates. It is not a potency ranking.

## Start here

1. **Check that the numbers reproduce:** run the three commands under "Check that it works" (a few seconds).
2. **Find the code or data behind a Methods section, a table or a figure:** use "Manuscript to repository map" below.
3. **Find a Supplementary table (S1 to S15):** `tables/README.md` lists, for every file, its table code in the published Supplementary Materials.
4. **Names that look unfamiliar** (`4zjiA`, `V3`, `Job 4`, `cohort A`, `top200`): see "Terms and conventions".

## Check that it works

```bash
python3.13 -m venv .venv && . .venv/bin/activate
pip install -r pak1-consensus-scoring/requirements.txt
bash reproduce/run_reproduction.sh "$(which python)"
```

The script re-runs stage 1 (`06_consensus.py`) and stage 2 (`08_final_ranking.py`) of the ranking from the stored
intermediate tables in `reproduce/inputs/` and compares the result with the shipped final ranking, the frozen stage-1
ranking and the MM-GBSA correction fits. It ends with `OK` and exit status 0 when every table is identical. The
library structures are not distributed, so the ligand flags (`03_assay_flags.py`) enter as a stored table and only the
script's built-in self-test is run.

The analysis scripts of the revision can be re-run as well, from the files of this repository only:

```bash
bash scripts/revision_analysis/run_revision_analysis_from_repo.sh
```

It regenerates 26 tables of `tables/` and `tables_with_supplier_ids/` and compares each with the shipped table: 25 are
checked byte-identically, and `T11a` (regression coefficients) is checked within a `1e-10` relative/absolute numeric tolerance,
because the least-squares solution differs in the last digits (about 4e-13) between CPUs. It ends with `RESULT: OK` and exit
status 0 only if all 26 match. It needs numpy, pandas, scipy and RDKit (`scripts/revision_analysis/requirements-analysis.txt`). The scripts that need library structures or docked poses
cannot be re-run; the README of `scripts/revision_analysis/` lists which these are and why.

Docking and MM-GBSA outputs may vary slightly across hardware and software versions; the shipped tables are the reference.

## Where the Data Availability Statement items are

| item in the Data Availability Statement | where |
|---|---|
| receptor structures used for docking, with SHA-256 checksums | `structures/prepared_receptors/` (PDB for PLIP and MM-GBSA, PDBQT for Uni-Dock) and `SHA256SUMS.txt` in the same folder; the same hashes with the box centres are in `tables/T12a_receptors_docking_box_and_file_hashes.csv` |
| docking configuration (Uni-Dock 1.1.0, box centres and sizes, exhaustiveness 16, seed 42) | `pak1-consensus-scoring/scripts/config.py` and the command line in `01_dock.py`; `tables/T12a_...` |
| scripts for ligand flagging | `pak1-consensus-scoring/scripts/03_assay_flags.py` |
| scripts for docking analysis | `04_pose_descriptors.py`, `05_pose_agreement.py`; regression of the docking score: `scripts/revision_analysis/b9_docking_regression.py` |
| scripts for consensus scoring | `06_consensus.py`, `08_final_ranking.py` |
| scripts for MM-GBSA analysis | `pak1-consensus-scoring/scripts/07_mmgbsa/` (release version) and `mmgbsa_job5/02_scripts/` (as run) |
| scripts for sensitivity analyses | `scripts/revision_analysis/` (b1, b2, b5, b5b, b7, b14), `scripts/pgeo_and_robustness_tests/`, `scripts/pipeline_history/` (V2, V3 builds with the 28 and 19 variant rankings) |
| scripts for tables and figures | `scripts/revision_analysis/` (b10 to b17, b22), `figures/`, `scripts/figure1_workflow_chart/` |
| ligand preparation (protonation with MolGpKa, 3D, PDBQT), docking and PLIP drivers, receptor QC, redocking, as run | `scripts/as_run/` (253 scripts with `INDEX.csv`), logs in `docs/as_run_logs/` |
| redocking and cross-docking of the crystal ligands | `validation/crystal_ligand_redocking_and_crossdocking/` |
| regression coefficients and standardization constants of the docking-score correction | `tables/T11a_docking_regression_coefficients.csv`, `tables/T11b_docking_standardization_constants.csv` |
| regression coefficients of the MM-GBSA correction | `pak1-consensus-scoring/results/mmgbsa_correction_fit.csv`; per receptor with confidence intervals: `tables/T09b_charge_correction_regression_per_receptor.csv` |
| the 35 custom SMARTS rules | `tables/T10b_custom_SMARTS_rules_as_implemented.csv` (35 rows, 48 patterns) and the `CUSTOM` dictionary in `03_assay_flags.py` |
| per-compound scores of the 200 prioritized candidates | `tables/T13b_final_top200_DEIDENTIFIED_for_supplement.csv` |
| ChemDiv catalog IDs of the 200 prioritized candidates | Supplementary Tables S10i, S14 and S15 of the manuscript; in this repository `tables_with_supplier_ids/` (S5b, S5g, S8d) and `tables/T13d_*` (S14, candidate codes only) |
| catalog IDs (no structures, no SMILES) of the 1,000 MM-GBSA-rescored Tier-1 and 24 re-docked compounds; pseudonyms for the other 5,972 library entries | `pak1-consensus-scoring/results/final_ranking.csv`, `reproduce/inputs/`, `mmgbsa_job5/` (see "Library identifiers and what is not included") |
| predicted poses of all Tier-1 compounds | not included (third-party library licensing terms); the docked poses of the top 15 are in `poses_top15/` |

## Manuscript to repository map

**Methods sections**

| manuscript section | where in this repository |
|---|---|
| 2.1 Library curation, ligand preparation, assay-interference flags, tiers | `scripts/as_run/PAK1_JOB4_LIGANDS/` (ligand pipeline as run); `pak1-consensus-scoring/scripts/03_assay_flags.py` and `pak1-consensus-scoring/data/protonation_flags.csv`; SMARTS rules `tables/T10b_*` (S10a); tier counts `tables/T10d_*` (S10c) |
| 2.2 Receptor selection and preparation | `structures/` (prepared receptors with SHA-256, SWISS-MODEL models, QC records); `tables/T12a_*` to `T12c_*` (S11c to S11e) |
| 2.3 Docking protocol, redocking, cross-docking, 24 re-docked compounds | `pak1-consensus-scoring/scripts/01_dock.py`, `config.py`; `validation/`; `redocked_24_compounds/`; `tables/T12d_*` (S12a), `T06b_*` (S6b) |
| 2.4 Ensemble screening and PLIP | `pak1-consensus-scoring/scripts/02_plip.py`; logs in `docs/as_run_logs/` |
| 2.5 Consensus scoring (P_dock, P_contact, P_geo, P_cons,1) | `pak1-consensus-scoring/scripts/04_pose_descriptors.py`, `05_pose_agreement.py`, `06_consensus.py`; regression `tables/T11a_*`, `T11b_*` (S11a, S11b); axes and variants `tables/T03*`, `T04*` (S4), `T05*` (S5) |
| 2.6 MM-GBSA rescoring, correction, final score (P_cons,2) | `pak1-consensus-scoring/scripts/07_mmgbsa/`, `08_final_ranking.py`, `pak1-consensus-scoring/results/mmgbsa_correction_fit.csv`; the run itself in `mmgbsa_job5/`; `tables/T09*` (S9) |
| 2.7 Statistics, software versions, frameworks | `scripts/revision_analysis/`; requirements files (see "Software"); frameworks `tables/T08*` (S8); descriptors `tables/T10h_*`, `T10i_*` (S10g, S10h) |

**Tables and figures of the manuscript**

| item | where |
|---|---|
| Table 1 (library descriptors) | `tables/T10h_*` (RDKit versus DataWarrior values, S10g) |
| Table 2 (cross-docking RMSD matrix) | `tables/T12d_*` (S12a); raw files in `validation/crystal_ligand_redocking_and_crossdocking/` |
| Appendix Table A1 (six reference inhibitors) | `tables/T07a_*` to `T07c_*` (S7); controls in `mmgbsa_job5/07_controls/` |
| Appendix Table B1 (15 best-ranked compounds) | `poses_top15/` and the final ranking `pak1-consensus-scoring/results/final_ranking.csv`; correspondence table S15 is in the Supplementary Materials |
| Table S1 (200 prioritized candidates, candidate codes P001 to P200) | `tables/T13b_*` |
| Tables S2 to S15 | `tables/README.md` (file to table code) and `tables_with_supplier_ids/README.md` |
| Figure 1 (workflow) | `scripts/figure1_workflow_chart/`; the counts are recomputed by `scripts/revision_analysis/b16_flow_diagram.py` |
| Figure 2 (receptor superposition) | no script in this repository; the superposition values are in `tables/T12c_*` (S11e) |
| Figure 3 (docking-score correction) | `figures/combined_docking_size_correction_and_mmgbsa/Fig1_docking_size_correction.*` |
| Figure 4 (MM-GBSA correction) | `figures/combined_docking_size_correction_and_mmgbsa/Fig2_mmgbsa_residualisation.*` |
| Figure 5 (Bemis-Murcko frameworks) | no figure script; the data are in `tables/T08*` and `tables_with_supplier_ids/T08d_*` (S8) |
| Figure 6 (structures of the 15 best-ranked compounds) | `figures/figure5_top15_structures/` (folder name from the earlier draft), script `scripts/revision_analysis/b17_figure5.py` |
| Figure 7 (two predicted poses) | inputs in `figures/figure6_inputs/` (folder name from the earlier draft); distances checked by `scripts/revision_analysis/b19_fig6_caption_check.py`; poses in `poses_top15/` |

`figures/README.md` explains the two other figure folders, which hold earlier working versions that are not figures of the current manuscript.

## Folders

| folder | content |
|---|---|
| `pak1-consensus-scoring/` | the code repository: scripts 01 to 08, `config.py`, protonation flags, the shipped final ranking and correction fits, a reference test. Pinned requirements in `requirements.txt` (Python 3.13) and `requirements-rdkit2023.txt` (Python 3.12) |
| `reproduce/` | stored stage-1 and stage-2 inputs, the frozen tables to compare with, `run_reproduction.sh` |
| `structures/` | prepared receptors with SHA-256, crystal structures (4ZLO, 4ZJI, 4ZJJ), SWISS-MODEL models before Dock Prep, the crystal protein and ligand files read by scripts 04 and 05, the receptor preparation and QC records, the unrepaired 4ZJI chain D receptor that was not used |
| `mmgbsa_job5/` | the MM-GBSA run (1,024 compounds x 4 receptors): scripts as run, logs, energies, per-pose and per-compound analysis, sensitivity runs, controls, igb=2 versus igb=5 comparison, environment record |
| `scripts/as_run/` | the scripts of the Job 4 run and of the checks and re-docking studies, as found apart from the path and identifier replacements described in its README, with `INDEX.csv` and a README |
| `scripts/revision_analysis/` | scripts that produced the tables of the revision (requirements in `requirements-analysis.txt`); its `README.md` says which of them re-run from this repository, and `run_revision_analysis_from_repo.sh` re-runs them |
| `inputs_revision_analysis/` | the input tables of those scripts: 15 files copied unchanged, 1 inner checksum list with four receptor lines updated and 4 tables with the compound-structure columns (SMILES) removed; `INPUTS.csv` lists every input of every script, `DERIVED_FILES.csv` the four derived tables |
| `scripts/` | all scripts, grouped by purpose; see `scripts/README.md` (`pipeline_history/` holds the build, check and viewer scripts of the V2 and V3 consensus tables) |
| `scripts/pgeo_and_robustness_tests/` | pose-geometry variants, ablations, six-binder statistics, pocket volume, cross-docking checks |
| `scripts/figure1_workflow_chart/` | Figure 1 (matplotlib), its checker and the specification it is built from |
| `figures/` | figure scripts and their outputs, the Figure 6 (top-15 structures) and Figure 7 (docked poses) inputs; see `figures/README.md` (the folder names `figure5_top15_structures` and `figure6_inputs` come from the numbering of the earlier draft) |
| `tables/` | analysis tables without supplier identifiers, and the supplementary analysis workbook without identifiers (50 sheets) |
| `tables_with_supplier_ids/` | the three 200-compound candidate tables that carry ChemDiv catalog IDs and no structures (`T05b`, `T05f`, `T08d`) |
| `poses_top15/` | docked poses of the 15 best-ranked compounds (V3 ranks 1 to 15, the compounds of Figure 6 and Table B1; the docked poses of Figure 7) in the four receptors, one SDF per receptor, and their consensus table |
| `reference_binders/`, `redocked_24_compounds/` | known-binder ranks; the 24 re-docked compounds with their reports |
| `validation/` | redocking and cross-docking of the crystal ligands (outputs, logs, summary matrix); see its README |
| `docs/` | the column dictionaries of the V2 and V3 tables, logs of the run, software versions; see its README |
| `checks/` | the logged numerical checks of the analysis scripts (one row per check) |

## Terms and conventions

| term | meaning |
|---|---|
| Tier 1 / 2 / 3 | 5,011 / 635 / 1,350 library compounds: eligible for ranking / borderline protonation (docked, not ranked) / excluded (Section 2.1, `tables/T10d_*`) |
| prioritized candidates | the 200 best-ranked compounds of the final four-axis ranking (Table S1, codes P001 to P200) |
| `P_cons,1`, `P_cons,2` | the three-axis (first-stage) and four-axis (final) consensus scores of the manuscript; in files and columns `p_cons` (three-axis) and `P_cons_V3` (four-axis); Table S1 names the four-axis columns `rank_v3` and `consensus_score_v3` |
| `V2`, `V3` | internal labels of pipeline iterations that remain in file and column names: V2 = three-axis score with the revised protonation rules (and, for the 24 re-docked compounds, their revised states); V3 = with the MM-GBSA axis added |
| Job 4, Job 5 | working names of the docking run (Job 4) and the MM-GBSA run (`mmgbsa_job5/`); `11Oct` in some headings is the docking run on which the ranking is based |
| cohort A / cohort B | the 1,000 MM-GBSA-rescored Tier-1 compounds / the 24 re-docked compounds (cohort B is scored but not ranked) |
| `top200`, `top 200` in names | the 200 best-ranked compounds of the ranking named in the label (for the final ranking: the 200 prioritized candidates; "stage-1 top 200" is the first-stage selection) |
| `as_run` | scripts and logs kept as they were run, with machine paths and identifiers replaced as described in `scripts/as_run/README.md` |
| receptor labels | see "Receptor labels" below |

`V2` and `V3` are internal labels only; the manuscript names the scores `P_cons,1` and `P_cons,2`.

## Receptor labels

The code, files and tables label the four receptors `4zloA`, `4zjiA`, `4zjiD` and `4zjjA`. The label `4zjiA` is
chain B of 4ZJI (the prepared file `4zjiAdockprep.pdb` carries chain ID B); the manuscript calls it 4ZJI-B, and Table S1 and the Supplementary Tables call it `4zjiB` (the file names in Table S11c keep the prefix `4zjiA`). The full
table, with the crystal ligand that defines each box and the residue offsets, is in
`pak1-consensus-scoring/README.md`; the evidence for the assignment is in `structures/README.md`.

## Software

Three pinned Python environments, each tested in a fresh virtual environment:

| file | Python | packages | use |
|---|---|---|---|
| `requirements.txt` (root; identical pins in `pak1-consensus-scoring/requirements-rdkit2023.txt`) | 3.12 | numpy 1.26.4, pandas 2.2.3, rdkit 2023.9.6 | the RDKit release cited as reference [21] of the manuscript (2023.09.6); `reproduce/run_reproduction.sh` (0 differences) |
| `pak1-consensus-scoring/requirements.txt` | 3.13 | numpy 2.5.3, pandas 3.0.5, rdkit 2026.9.1 | the set tested end to end; `reproduce/run_reproduction.sh` (0 differences) |
| `scripts/revision_analysis/requirements-analysis.txt` | 3.13 | numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, rdkit 2026.9.3 (plus matplotlib, Pillow, openpyxl, python-docx for figures and workbook) | the revision analyses |

Section 2.7 of the manuscript states pandas 3.0.5 and SciPy 1.18.1 and says that the package versions are pinned in the three requirements files listed above; the pandas, NumPy and SciPy versions of the manuscript are those of the second and third rows. RDKit 2023.09.6 was built against NumPy 1.x and has no wheel for Python 3.13, so it is paired with NumPy 1.26.4 on Python 3.12; under NumPy 2.x it
prints a compatibility error at import and crashes in calls that pass arrays between RDKit and NumPy. `reproduce/README.md` states what is compared.
Programs that are not Python packages: Uni-Dock 1.1.0, PLIP 3.0.1 with Open Babel 3.1.0, AmberTools 26.0 (MMPBSA.py 14.0) and pmemd.cuda of Amber 26.
Versions and where each was recorded: `docs/VERSIONS_AND_ENVIRONMENTS.md`.

## License and citation

The code, scripts and the authors' own tables are released under the MIT License (`LICENSE`). The license does not cover the
vendor-supplied ChemDiv library or anything derived from its structures, which is not distributed (see below). How to cite: `CITATION.cff`.

## Library identifiers and what is not included

ChemDiv catalog IDs (no structures, no SMILES) are provided for the 1,000 MM-GBSA-rescored tier-1 compounds and the 24
re-docked compounds (1,024 compounds; `pak1-consensus-scoring/results/final_ranking.csv`, `reproduce/`, `mmgbsa_job5/`), with
the identifiers of the six reference inhibitors. The remaining 5,972 library entries are deterministically pseudonymized: each
appears as `<catalog ID of the nearest released compound before it in ID order>+LIB_nnnn` (`nnnn` = 0001 to 5972; `!LIB_nnnn` for
the 10 entries that precede all released IDs). All 6,996 rows are kept and the pseudonyms keep the sort order of the original IDs,
so the scores, regressions, percentiles and the tie-breaks by identifier are unchanged. A pseudonym cannot be traced back to a
catalog ID from this repository. `tables_with_supplier_ids/` provides the three 200-compound candidate tables (`T05b`, `T05f`,
`T08d`), all of whose compounds are among the 1,024 released IDs. The raw vendor SDF and SMILES files, any table with library
structures, the predicted poses of all compounds except the top 15 (`poses_top15/`), the five MM-GBSA complex archives (two of
them 1.36 GB) and raw docking outputs are not redistributed (third-party commercial library licensing terms; file size).

## Use of generative AI

Generative AI (Claude, Anthropic) was used to assist with Python script development and data processing. All AI-assisted outputs were reviewed and verified by the authors, who take full responsibility for the content of the publication.
