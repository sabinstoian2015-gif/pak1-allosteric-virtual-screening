# Input tables of the revision-analysis scripts

The scripts in `scripts/revision_analysis/` read their input tables from several result folders of the project. The
folder names here are those original folders, so a path in a script can be followed to the file in this folder.

| | files | what they are |
|---|---|---|
| copied unchanged | 15 | per-pose MM-GBSA energies, model fits, sensitivity-variant tables, receptor transform, pairwise pose RMSDs, the six published reference inhibitors, the Gln413 test, the 24 re-docked compounds, and the table of the 15 top-ranked compounds |
| copied with four checksum lines updated | 1 | the hash list of the top-15 package (the four receptor lines carry the SHA-256 values of the prepared receptors deposited in `structures/prepared_receptors/`) |
| copied with the compound-structure columns removed | 4 | the master table of the V3 ranking, the library flag and pose-metric table, and two tables on the 24 re-docked compounds |

`INPUTS.csv` has one row for every input of every script (original folder, file, size, SHA-256, status, and where the file
is in this repository). Of its 53 rows, 15 are copied unchanged, 1 is copied with four checksum lines updated, 4 are copied with the structure columns removed, 21 are
the same bytes at another place in this repository (receptors, release scripts, the 24-compound re-dock, the PGEO tests), 1 is the top-15 table without its structure columns, 1 is `build_v3.py` with comment lines edited for release (the variable definitions read by a1 and b1 are unchanged)
and 10 are not included. The 10 not included are the docked poses of library compounds (one SDF of 66,214,550 bytes), seven
structure-derived intermediate files and caches written by scripts b5, b6, b8 and b10 inside the analysis workspace, and
the manuscript text read by b12 (a Word file and its text extract).

## The four derived tables

Each derived file has the name of the original plus `__SMILES_columns_removed`. Only the named columns were removed; every
other cell, the row order and the header order are those of the original. `DERIVED_FILES.csv` records, for each file, the
SHA-256 and size of the original and of the derived file, the number of rows, the columns removed and the result of a
read-back comparison (all retained cells identical to the original, same row order). The original files are not changed.
A retained text column was also scanned for structure-like strings; the only hits are text labels (substructure-rule names
such as `Michael_acceptor_1` and a pKa explanation in `vetoes_json`).

| derived file | columns removed |
|---|---|
| `job4alternate ranking consensus V3 mmgbsa/ranking_consensus__SMILES_columns_removed.csv` | `smiles_docked_state`, `smiles_parent` |
| `job4alternate ranking consensus V2 protonation/inputs/library_flags_and_pose_metrics_all_6996__SMILES_columns_removed.csv` | `parent_neutral_smiles`, `final_smiles_protonation_state` |
| `job4alternate ranking consensus V2 protonation/V2_changes/changes_24_compounds__SMILES_columns_removed.csv` | `smiles_11Oct`, `smiles_V2` |
| `PAK1_JOB4_PROTONATION_V2/changed_compounds_24__SMILES_columns_removed.csv` | `final_smiles`, `final_smiles_v2` |

`scripts/revision_analysis/run_revision_analysis_from_repo.sh` gives these files the names the scripts expect, in a work
folder outside the repository, so the originals' names are not needed.

## Identifiers

The tables name library compounds by their library identifier (`ligand_id`), as `pak1-consensus-scoring/results/final_ranking.csv`
does: the ChemDiv catalog ID for the 1,000 MM-GBSA-rescored tier-1 compounds and the 24 re-docked compounds, and a pseudonym
for the remaining 5,972 library entries. The pseudonym scheme for the 5,972 library entries outside the 1,024 released compounds is described once, in the top-level `README.md` ("Library identifiers and what is not included"). The tables carry identifiers only, no
structures or SMILES.
