# Tables that name individual library compounds by supplier ID

These three tables contain supplier IDs of library compounds and no structures. They are the 200-compound candidate tables (ChemDiv catalog IDs); the folder can be removed without affecting any script in `../pak1-consensus-scoring/` or `../reproduce/`.

| file | rows | distinct supplier IDs | table in the published Supplementary Materials |
|---|---|---|---|
| `T05b_pose_metric_per_compound_top200.csv` | 200 | 200 | Table S5b |
| `T05f_pose_metric_worked_example.csv` | 1 | 1 | Table S5g |
| `T08d_top200_frameworks_shared_by_two_or_more_compounds.csv` | 13 | 42 | Table S8d |

The manuscript lists the supplier identifiers of the 200 prioritized candidates in Supplementary Tables S10i, S14 and S15; those tables are part of the Supplementary Materials, not of this folder. In this repository `tables/T13b_*` (Table S1) and `tables/T13d_*` (Table S14) carry the candidate codes (P001 to P200) without supplier identifiers.
