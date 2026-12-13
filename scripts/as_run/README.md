# Scripts as they were found in the project folders

These are copies of the scripts that ran the pipeline before the
cleaned scripts of `../../pak1-consensus-scoring/scripts/` were written, plus the scripts of the checks and re-docking
studies. Paths inside them are those of the machines they ran on (`/root/...` on the rented GPU instance,
`/mnt/c/Users/...` or `C:\Users\...` on the laptop); they were not edited, apart from the replacements listed in the notes at the end of this file. `INDEX.csv` lists every file (path under the
project folder, size and SHA-256 of the file as deposited here, source folder, `identical_to` = first path with the same content, number of library
supplier IDs found in the text, whether it contains a home or root path). 253 files, 113 different contents: the same
script often exists in several folders.

| folder here | files | content |
|---|---|---|
| `PAK1_JOB4_LIGANDS/` | 59 | `molgpka/remote/` is the working folder of the Job 4 run: ligand preparation (`lig/stage1_parent.py`, `stage3_3d.py`, `stage3dw_coords.py`, `stage4_pdbqt.py`, their checks `check1` to `check4_*.py`, drivers `run_ligand_pipeline.sh` and `run_ligand_pipeline_dw.sh`; `molgpka_core.py` and `run_library.py` call MolGpKa), docking (`dock/`, `full/full_docking.py`, `full/plip_run.py`, `full/gnina_run.py`, post-processing and checks), `post/` (assay filters, final tables), `redock/` (redocking, cross-docking, conformer test, protonation variants), `protein_qc_remote.py`. `ionize_rules.py` and `run_ionize_library.py` (top level) are a rule-based protonation with a Dimorphite-DL comparison; the Methods name MolGpKa, and which result, if any, used the rule-based files was not established |
| `PAK1_JOB4_RESULTS_FINAL/` | 108 | `instance_backup/remote/` and `instance_backup2/remote/`: copies of the same `remote` folder saved from the GPU instance at two times |
| `PAK1_JOB4_PROTONATION_V2/` | 51 | `molgpka_core_v2.py` (MolGpKa wrapper with the V2 rules), `diff_v2.py`, `redock24/` (re-docking and PLIP of the 24 compounds whose state changed), `nvs_redock/` (re-docking of the six reference compounds), `gln413_test/`, `native_mmpbsa/` (single-frame MM-GBSA / MM-PBSA of the co-crystal complexes with the V2 protonation states; Amber inputs for each receptor) |
| `PAK1_JOB4_RERUN_PACKAGE/` | 5 | receptor QC scripts (`preflight_qc.py`, `stage_qc.py`, `stage_qc_run.py`), `gpu_idle_check.sh`, and `job2_shared_config.py`, which holds the box centres, the residue offsets and a label for each receptor (`4zjiA_chainB_4OQ`, `4zjiD_chainA_4OQ`, `4zjjA_chainA_4OR`, `4zloA_chainA_4PV`) |
| `PAK1_JOB4_PREFLIGHT/` | 3 | the same three QC scripts (identical content) |
| `PAK1_JOB4_CONSENSUS/` | 2 | earlier ensemble z-score scripts (superseded by `06_consensus.py`) |
| `PAK1_JOB4_POTENCY_EXTRA/` | 2 | `noH_exh125/.../frame_check.py` and `vinaxb_six_raw/.../rmsd.py`, helpers of the rescoring checks of the crystal ligands (Vinardo, GNINA, Vina-XB); these engines are not reported in the manuscript |
| `PAK1_TOP15_V3_poses_and_receptors/` | 6 | scripts that built and verified the top-15 pose package (`../../poses_top15/`) |
| `job4alternate ranking*` | 17 | builders and checks of the earlier consensus rankings (V1, best-score ranking) and of the all-poses package |

## Differences between copies of the same script

`PAK1_JOB4_LIGANDS/molgpka/remote/` (57 scripts) and the two instance backups hold the same scripts under the same names,
with these exceptions: `lig/check1_parent.py` differs (the local copy reads the expected number of compounds and the
reference compound from environment variables, with the library values as defaults; the two backups, which agree with
each other, hard-code 6,996 and !LIB_0001); `redock/make_six_source.py`, `redock/prep_raw_crystal.py`,
`redock/run_six_pipeline.sh` and `redock/six_dock.py` exist only in the local copy, and `redock/ranking_matrix.py` in the
local copy and the later backup.

## Not copied

The earlier docking runs (Jobs 1 and 2: 22 docking job-orchestration and monitoring scripts), seven identical copies of
those scripts inside the re-run package, and four helper scripts that handle access to the compute instance (they contain credentials and are excluded).

Pre-release note (8 December 2026): local absolute paths in these files (the author's Windows path and `/home/<user>/` paths) were replaced by `<PROJECT_ROOT>` and `<HOME>`; set them to your own folders to run a script.

Pre-release note (11 December 2026): where a script or log named one of the 5,972 library entries that are not among the 1,024 released compounds, the catalog ID was replaced by its pseudonym (not the 1,024 released IDs). The pseudonym scheme for the 5,972 library entries outside the 1,024 released compounds is described once, in the top-level `README.md` ("Library identifiers and what is not included"). The size and SHA-256 columns of `INDEX.csv` describe the files after both replacements.
