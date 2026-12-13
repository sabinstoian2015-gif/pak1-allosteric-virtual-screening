# Reproduce the ranking from the stored intermediate tables

```bash
pip install -r ../pak1-consensus-scoring/requirements.txt
bash run_reproduction.sh "$(which python)"
```

Runs in a few seconds (about 3 s when the files are already cached and 6 to 10 s on a first run, on one core, in the tests of 8 December 2026) and writes `output/` (`stage1.csv`, `final.csv`, `mmgbsa_correction_fit.csv`,
`selftest.txt`, `run_log.txt`). Exit status 0 and a final `OK` mean that every comparison below found no difference.

| step | script | compared with |
|---|---|---|
| self-test | `03_assay_flags.py --selftest` | its built-in cases (PASS) |
| stage 1 | `06_consensus.py` | `expected/stage1_frozen_V2_reduced.csv`: tier, rank, limiting family, `p_dock`, `p_cont`, `p_geo`, `p_cons` and the inputs of the three families, 6,996 compounds, 5,011 in tier 1 |
| stage 2 | `08_final_ranking.py` | `../pak1-consensus-scoring/results/final_ranking.csv` (via `tests/check_reference.py`) and `results/mmgbsa_correction_fit.csv` |

Expected result: every line reports `0 differences`, the largest difference in the correction-fit table is below 1e-9
(0 in the tested environments), and the last line is `OK`. Stage 2 uses 1,000 scored and 24 re-docked compounds and
C = 0.503093194971. `tests/check_reference.py` compares ranks, p values (to 1e-12) and limiting families of the final
ranking; the printed z-score columns `gbsa_z_*` are not part of that check and can differ by 1e-11 between NumPy/pandas
builds (`../docs/VERSIONS_AND_ENVIRONMENTS.md`). `requirements-rdkit2023.txt` (Python 3.12) gives the same result.

## Inputs

| file in `inputs/` | what it is | where it comes from |
|---|---|---|
| `descriptors_V2_anchor.csv` | output of `04_pose_descriptors.py`, one row per compound and receptor (27,984 rows); first-run rows plus the rows of the 24 re-docked compounds | V2 `inputs/anchor.csv` (byte copy) |
| `descriptors_first_run_anchor.csv` | the same table from the first docking run, passed as `--descriptors-ref` so that the Z-score means, SDs and the size/logP fit stay those of the full first run | `job4alternate ranking consensus/inputs/anchor.csv` (byte copy) |
| `pose_agreement_ligands.csv` | output of `05_pose_agreement.py`, one row per compound | V2 `inputs/ligands.csv` (byte copy) |
| `plip_interactions_stage1.csv.gz` | output of `02_plip.py`, one row per interaction (233,840 rows): the first-run table (233,817 rows) with the rows of the 24 re-docked compounds (749) replaced by their rows after re-docking (772) | `PAK1_JOB4_RESULTS_FINAL/instance_backup2/full_plip_vina_interactions.csv` and `PAK1_JOB4_PROTONATION_V2/redock24/plip/plip_v2_interactions.csv`; gzip without time stamp |
| `parents_mw.csv` | `ligand_id`, molecular weight of the neutral parent | `mw` column of the V2 library table; the structure column is not copied |
| `assay_flags.csv` | output of `03_assay_flags.py` (6,996 compounds: 1,113 HIGH_RISK, 1,760 CAUTION, 4,123 CLEAN) | regenerated from the library parent structures with `requirements.txt`; equals the stored verdict, alert sum, categories and logP of all 6,996 compounds |
| `cohort_manifest_reduced.csv` | the 1,000 scored tier-1 compounds (cohort `A_top1000_clean`) and the 24 re-docked ones (`B_V2_redocked_24`) with net charge | Job 5 `01_results_main/cohort_manifest.csv` (SHA-256 ae929e67225688d20165ac7d2ea0a33cc650118c46cc686e5f748f1a42cb1327) without the `smiles_docked_state` column, which `08_final_ranking.py` does not read |
| `all_complexes_main.csv` | single-point GB energies of the 4,096 complexes (all energy terms and gates) | Job 5 `01_results_main/all_complexes_main.csv` (byte copy) |
| `expected/stage1_frozen_V2_reduced.csv` | the stage-1 ranking that was frozen before MM-GBSA was added (17 columns) | columns of V2 `ranking_consensus.csv` (SHA-256 a6ab22fa5d25a057d98196674b0dff9831ae30978cb1c292efffa9c37a10e146) |

Identifiers: `ligand_id` is the ChemDiv catalog ID for the 1,024 released compounds (1,000 MM-GBSA-rescored and 24 re-docked) and a pseudonym for the other 5,972 library entries. The pseudonym scheme for the 5,972 library entries outside the 1,024 released compounds is described once, in the top-level `README.md` ("Library identifiers and what is not included").

`bestZ` is stored with four decimals in the frozen table and is compared after rounding to four decimals; all other
columns are compared to 1e-9.

`cohort_manifest_reduced.csv` and `expected/stage1_frozen_V2_reduced.csv` have the same values, cell by cell, as the
columns of the tables they were taken from; only the number formatting differs (for example `1` is written `1.0` and
`-1.6830` is written `-1.683`). `parents_mw.csv` equals the two columns of its source table cell by cell, and
`plip_interactions_stage1.csv.gz` equals the first-run table without the rows of the 24 compounds followed by their
re-docked rows, in that order, cell by cell.

## What is not re-run here

`03_assay_flags.py` on the structures (the vendor library is not distributed), `04_` and `05_` (need the poses),
`01_dock.py` (Uni-Dock and a GPU), `02_plip.py` (PLIP) and `07_mmgbsa/` (AmberTools, pmemd.cuda and a GPU).
