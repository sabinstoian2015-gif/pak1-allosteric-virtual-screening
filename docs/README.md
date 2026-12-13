# Documents

| file or folder | content |
|---|---|
| `VERSIONS_AND_ENVIRONMENTS.md` | the software versions of the Methods, where else each was recorded, the environments tested for this release and the RDKit / NumPy question |
| `pipeline_history_readmes/` | the column dictionaries of the V2 (protonation) and V3 (MM-GBSA) consensus tables |
| `as_run_logs/` | logs of the Job 4 run saved from the GPU instance: receptor QC (`protein_qc.txt`), docking and post-docking logs, the ligand pipeline log, the cross-docking log, the final-table build log and the assay-filter log (`nov_filters_log.txt`, 430 supplier IDs); unchanged |

The logs in `as_run_logs/` are the unchanged outputs of the runs, apart from the identifier replacements described in `../scripts/as_run/README.md`.
