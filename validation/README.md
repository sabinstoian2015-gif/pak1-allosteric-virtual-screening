# Validation files

## `crystal_ligand_redocking_and_crossdocking/`

Redocking, cross-docking and diagnostic dockings of the crystal ligands (4PV of 4ZLO, 4OQ of 4ZJI chains B and D, 4OR of
4ZJJ) and of the six published reference compounds. None of these compounds belongs to the screened library. 223 files,
copied unchanged from `PAK1_JOB4_RESULTS_FINAL/instance_backup2/redock/` (the folder as saved from the GPU instance) and
`PAK1_manuscript_package/cross_docking_matrix.txt`.

| file or folder | content |
|---|---|
| `cross_docking_matrix.txt` | the summary of the 16 cross-dockings (four crystal ligands into four receptors, Uni-Dock 1.1.0, exhaustiveness 16, seed 42): top-pose score, RMSD to the ligand's own crystal pose after superposition, modes within 2 A, quality of the superposition. The file's own summary: top pose within 2 A in 10 of 16 (cognate receptor 4 of 4, other receptors 6 of 12); cognate-receptor RMSD 0.18 / 0.28 / 0.29 / 0.25 A (4PV / 4OQ B / 4OQ D / 4OR). Its header states that receptor `4zjiA` is chain B of 4ZJI |
| `redock/cross/` | the 16 cross-dockings (`out_<ligand>__<receptor>` poses and logs), written by `crossdock.py` |
| `redock/raw/`, `redock/raw16/`, `redock/out/`, `redock/out_var/`, `redock/native/` | redocking of the crystal ligands taken from the deposited PDB files and of diagnostic variants of the input (neutral, crystal conformer with the pipeline protonation); related scripts (not mapped folder by folder): `raw_crystal_redock.py`, `make_native_inputs.py`, `make_variants.py`, `redock_dock.sh`, `redock_variants.sh`, `rmsd_redock.py` |
| `redock/conf/` | the ring-conformer test (300 conformers per ligand; `ENS` = 10 diverse conformers chosen without the crystal, `ORACLE` = the conformer closest to the crystal), script `conformer_test.py` |
| `redock/dim/`, `redock/neutral/`, `dimorphite_states.json`, `dim_*_log.txt` | docking of the Dimorphite-DL protonation states of the crystal ligands, script `dimorphite_variants_dock.py` |
| `redock/crystprot/`, `redock/ligand_pdbqt/`, `ligands_3d.sdf`, `parents.csv`, `states.csv`, `manifest.csv` | the inputs: crystal proteins, ligand PDBQT files with their SHA-256 values, 3D structures and parent SMILES of the reference compounds |

The scripts named here are in `../scripts/as_run/` (`.../remote/redock/`). The folder names are those of the run; this
file does not map every subfolder to a script.
