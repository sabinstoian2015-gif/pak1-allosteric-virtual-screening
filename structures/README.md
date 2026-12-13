# Structures

## The four receptors

| label | PDB entry, chain | crystal ligand | prepared receptor | chain ID in the prepared file | residue offset |
|---|---|---|---|---|---|
| `4zloA` | 4ZLO, chain A | 4PV | `4zloAdockprep.pdb`, `4zloA_receptor_H.pdbqt` | A | 248 |
| `4zjiA` | 4ZJI, **chain B** | 4OQ | `4zjiAdockprep.pdb`, `4zjiA_receptor_H.pdbqt` | B | 246 |
| `4zjiD` | 4ZJI, chain D, Gln413 changed to Ala | 4OQ | `4zjiDdockprepglnchangedtoala.pdb`, `4zjiD_Gln413Ala_receptor_H.pdbqt` | A (the SWISS-MODEL model of chain D is written as chain A) | 246 |
| `4zjjA` | 4ZJJ, chain A | 4OR | `4zjjAdockprep.pdb`, `4zjjA_receptor_H.pdbqt` | A | 246 |

Where the assignment of `4zjiA` to chain B is recorded:

* `crystal_reference_for_scripts_04_05/raw_crystal_info.json`: PDB 4ZJI, chain B, ligand 4OQ, box centre -31.938, 47.232,
  14.324 = the `4zjiA` box centre in `config.py`; the file gives the box centres of all four labels and they equal the
  `config.py` centres;
* `models_before_dock_prep/4zjiAmodel.pdb`: chain B; every ATOM record of `4zjiAdockprep.pdb`: chain B, residues 8 to 294;
* `../scripts/as_run/PAK1_JOB4_RERUN_PACKAGE/05_reference_structures/job2_shared_config.py`: the labels
  `4zjiA_chainB_4OQ` and `4zjiD_chainA_4OQ` (the model of chain D is written as chain A);
* `../validation/crystal_ligand_redocking_and_crossdocking/cross_docking_matrix.txt`: "4zjiA = 4ZJI chain B (the 'A' is
  the chain label of the model file)".

## Folders

| folder | content |
|---|---|
| `prepared_receptors/` | the eight files docked and analysed (PDB with hydrogens for PLIP and MM-GBSA, PDBQT for Uni-Dock) and `SHA256SUMS.txt` (`sha256sum -c SHA256SUMS.txt`) |
| `crystal_structures/` | 4ZLO, 4ZJI and 4ZJJ as obtained from the PDB (4ZJI has chains A to D) |
| `models_before_dock_prep/` | the four SWISS-MODEL models (missing loops completed, canonical PAK1 sequence Q13153) before Dock Prep; the file for `4zjiD` is `4zjiD.pdb` |
| `crystal_reference_for_scripts_04_05/` | `<label>_protein.pdb` and `<label>_ligand_crystal.pdb` (the `$CRYSTAL` directory of `04_pose_descriptors.py` and `05_pose_agreement.py`) and `raw_crystal_info.json` (PDB, chain, ligand, box centre, gaps of every crystal chain) |
| `receptor_preparation_records/` | `PREFLIGHT_receptors.txt` and `STAGE_QC_receptors.txt` (the receptor that was used has Gln413 changed to Ala, residue 167 of the model) |
| `receptor_preparation_records/ref_from_docking_instance/` | two files saved from the docking instance: `4zjiD_GlnToAla_reference.pdb` (SWISS-MODEL model of chain D in which residue 167, Gln413, has only the five backbone and CB atoms left, residue name still GLN), and `ligand_prep_summary.json` (preparation record of the six reference compounds) |
| `not_used_for_screening/` | `4zjiDdockprep.pdb` and `4zjiD_receptor_H.pdbqt`: chain D with the Gln413 side chain as built by SWISS-MODEL; its NE2 lies 2.22 A from ligand atom N1 of 4OQ (measured in `receptor_preparation_records/STAGE_QC_receptors.txt`). Not used for docking; hashes in `tables/T12b_unmodified_Gln413_receptor_files_not_used_for_screening.csv` |

Residue 167 of the prepared `4zjiD` receptor (Gln413 in 4ZLO numbering) is ALA (N, CA, C, O, CB and hydrogens); the same
residue in the unrepaired file is GLN. In the `4zjiA` receptor it is GLN.

## The receptors on the docking instance

The folder saved from the GPU instance (`receptors/` and `receptors_pdb/` of `instance_backup2`, not copied here as such)
holds the four PDBQT and four PDB files that Uni-Dock and PLIP read. Their SHA-256 values are identical to those in
`prepared_receptors/SHA256SUMS.txt` (8 of 8). The same hashes are in `tables/T12a_receptors_docking_box_and_file_hashes.csv`.

In the five PDBQT files, the first line (`REMARK  Name = ...`) originally held the path of the docking input on the author's computer; it now holds only the
name of the input PDB file (December 2026). No other line was changed (every atom, coordinate and charge line is byte-identical), and the SHA-256
values and sizes in `SHA256SUMS.txt`, `tables/T12a_*`, `tables/T12b_*` and Table S11 are those of the files as shipped here.
