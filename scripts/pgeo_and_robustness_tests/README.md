# Pose-geometry (Pgeo) tests: what does Pgeo add?

Re-run: `python scripts/pgeo_variants.py results` (numpy, pandas, scipy; reads the V3 ranking table and the V2 `known_binders_would_rank.csv`).

## What was done
1. Reproduced Pgeo from the V3 table: it is the mean of the average-rank Tier-1 percentiles of `geo_mean_cons5`, `geo_in_pocket_nrec`, `geo_anchor_nrec`, `pose_agree_2A` (max difference 5e-13).
2. Measured how each of the four terms relates to Pcontact and Pdock (`results/component_overlap.csv`).
3. Rebuilt the Stage 1 consensus, min(Pdock, Pcontact, Pgeo variant), with five alternative Pgeo definitions and compared the top 200 (`results/library_variants_stage1_top200.csv`).
4. Placed the six Novartis compounds on the Tier-1 distributions of the same four terms (`results/six_binders_pgeo.csv`, `six_binders_spearman.csv`).

## Findings (Tier-1, n = 5,011)
| term | rho with Pgeo | rho with Pcontact | what it measures |
|---|---|---|---|
| geo_mean_cons5 | 0.68 | 0.44 | core residues within 4 A (largely the same information as Pcontact) |
| geo_in_pocket_nrec | 0.77 | 0.19 | pose centroid/coverage on the crystal ligand, receptors out of 4 |
| geo_anchor_nrec | 0.27 | 0.10 | Glu315 donor / amine anchor (builds in the dibenzodiazepine pharmacophore) |
| pose_agree_2A | 0.59 | -0.01 | poses of the 4 receptors agree within 2 A (information no other axis has) |

* Only `pose_agree_2A` is independent of Pcontact (rho -0.01). `geo_mean_cons5` overlaps with it (0.44).
* Pgeo as defined is a narrow axis (SD 0.16 vs 0.29 for Pdock and Pcontact) and limits 170 of the Stage 1 top 200.
* The top 200 depends strongly on the Pgeo definition (compounds shared with the current top 200): re-ranked Pgeo 159, three terms without the anchor 151, pocket + agreement 135, agreement only 115. The choice of Pgeo matters more than most other choices in the pipeline.

## Six known binders (c1, c2, c3, c5, c11, c13)
* Pgeo does not track potency: Spearman with pIC50 -0.03 (n = 6, not significant). The weakest binder, c1 (12 uM), has the highest Pgeo (0.92). Pgeo is a pose filter, not a potency predictor, so this is expected; it is still a reason not to read Pgeo as evidence of affinity.
* As a pass/fail filter it is mixed: five of six sit at Pgeo 0.70-0.92 (above the Tier-1 median), but c11 (4OQ, 323 nM) sits at 0.54 because only 2 of 4 receptors give an on-site pose (consistent with the 4OQ cross-docking misses).
* **Caveat that limits this test:** the six inputs were docked from the crystal conformers (c1, c11, c2) or carry the crystal tricycles (c5, c13, c3), and their own receptors are in the ensemble. These Pgeo values are therefore an upper bound. Docking independent conformers would be the fairer test; those poses were not kept.

## Not done
* Re-docking the six independent conformers (needs Uni-Dock).
* Pcontact for the six (needs PLIP on their poses).
* Variants were evaluated at Stage 1 only (no Pgbsa).
* None of this uses activity data for library compounds, so no variant can be called "better"; the table shows how much each choice moves the list.
