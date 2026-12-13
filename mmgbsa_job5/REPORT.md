# REPORT - single-point MM-GBSA of 1,024 PAK1 compounds on four receptors (Job 5)

Date 2026-10-15. Method, justification of every step and limitations: `README.md`. This report contains only results; the three text blocks at the end are the unedited output of the analysis scripts.

## Summary (what can and cannot be concluded)

1. **The calculation is complete and internally consistent.** 4,096 complexes (1,000 top-ranked tier-1 compounds + the 24 V2 re-docked compounds, each on 4zloA, 4zjiA, 4zjiD [Gln413Ala], 4zjjA) were relaxed with `pmemd.cuda` (GB-OBC1, igb=2) and scored by single-point MM-GBSA. All passed every automated gate (25 gate families, `gates_main.csv`); a re-run of 100 complexes was bit-identical; `pmemd.cuda` (double precision) matches `sander` to 4 decimals on the same structure.
2. **Every energy term is saved** (BOND, ANGLE, DIHED, VDWAALS, EEL, 1-4 VDW, 1-4 EEL, EGB, ESURF, G gas, G solv, TOTAL) for complex, receptor, ligand and delta, per complex, in `01_results_main/all_complexes_main.csv`; the per-pose table with the ranking fields is `05_analysis/MMGBSA_master_per_pose.csv`.
3. **The dG values are a size-dependent, solvent-model-dependent rescoring energy, not binding free energies.** No entropy; one structure; solute dielectric 1 (not adjustable in this tool); single protonation state per compound. Correlation of mean dG with heavy-atom count is -0.66.
4. **It is largely independent of the consensus ranking** (rho 0.06; 3 of the top 50 shared), so it can serve as a second filter, but it should not be presented as validating or improving the ranking: there is no evidence in this work that it predicts potency.
5. **Receptor consistency is moderate** (rho 0.48-0.67 between receptors); 4zjiD agrees least; prefer compounds that score well on at least two receptors.
6. **Method dependence is large for GB vs PB** (rho 0.22 on 200 complexes) and small for restraint weight (rho >= 0.998) and for OBC1 vs OBC2 (rho 0.97, mean shift -2.6 kcal/mol).
7. **Positive controls do not rank potency** (six Novartis binders; within the neutral compounds the order is reversed, differences ~1 kcal/mol); n = 6 cannot establish or exclude a relation.

## Cohort composition

* Cohort A: `rank_consensus_clean` 1-1000 (955 neutral, 32 with charge -1, 13 with charge +1); cohort B: 24 V2 compounds (20 tier 2, 4 tier 3), outside the clean ranking.
* Poses flagged `pose_in_pocket = No` in the ranking table: 432 of 4,096 (10.5 %).
* Relaxation: median wall time per complex 37 s (GB only; PB runs longer); largest backbone RMSD 0.102 A; largest ligand heavy-atom RMSD 0.878 A; all 4,096 minimisations reached their gradient criterion (final RMS gradient: stage 1 median 0.0188, max 0.0200 kcal/mol/A; stage 2 median 0.0495, max 0.0500; none above the stop value).
* Topology fallback (stripped receptor/ligand topologies) was needed for 6 complexes (F107-1144 on all four receptors, V006-1123 on 4zjjA and 4zloA).

## Whole-dataset checks (`FINAL_GATES_main.txt`)

```
PASS no duplicate (ligand, receptor) rows (4096 rows)
PASS row set equals the manifest x 4 receptors (4096 expected; missing 0, extra 0)
PASS complexes passing every hard gate: 4096 of 4096
PASS every passed complex has a finite GB delta TOTAL
PASS delta TOTAL = delta G gas + delta G solv for every complex
PASS delta TOTAL = sum of its listed component deltas for every complex
PASS charge bookkeeping complex = receptor + ligand for every complex
PASS ligand charge in topology = net_charge_docked_state for every complex
PASS relaxation limits: max backbone RMSD 0.102 A, max ligand heavy-atom RMSD 0.878 A
PASS ligands with all 4 receptors scored: 1024 of 1024

GB delta TOTAL (kcal/mol) by receptor, all passed complexes:
  4zloA: n=1024 min -44.9 Q1 -32.3 median -28.8 Q3 -25.6 max -10.2
    outliers beyond 4 SD (0): []
  4zjiA: n=1024 min -51.7 Q1 -39.9 median -35.6 Q3 -31.3 max -14.0
    outliers beyond 4 SD (0): []
  4zjiD: n=1024 min -48.7 Q1 -38.5 median -34.4 Q3 -30.4 max -17.3
    outliers beyond 4 SD (0): []
  4zjjA: n=1024 min -57.1 Q1 -41.7 median -37.3 Q3 -32.8 max -13.6
    outliers beyond 4 SD (0): []

by net charge of the ligand (mean GB delta TOTAL, kcal/mol; compare only within a class):
  charge -1: n=140 mean -27.5 SD 7.0
  charge  0: n=3904 mean -34.2 SD 6.5
  charge  1: n=52 mean -37.4 SD 8.6

RESULT: ALL FINAL CHECKS PASSED
```

## Analysis of the main data (`05_analysis/ANALYSIS_REPORT.txt`)

```
MM-GBSA analysis of the top-1000 clean compounds + 24 V2 compounds on 4 receptors (single-point, relaxed with pmemd.cuda)
All energies kcal/mol. dG = DELTA TOTAL = complex - receptor - ligand, single trajectory (one relaxed structure), NO entropy term.

1. Per-term delta (mean +/- SD over all 4096 complexes), by receptor
  4zloA:
    delta VDWAALS  mean   -44.92  SD   5.88  min   -61.31  max   -28.29
    delta EEL      mean    -3.64  SD  36.40  min  -210.45  max   170.33
    delta 1-4 EEL  mean     0.00  SD   0.00  min    -0.00  max     0.00
    delta EGB      mean    25.26  SD  36.13  min  -149.18  max   224.78
    delta ESURF    mean    -5.65  SD   0.70  min    -7.59  max    -3.57
    delta G gas    mean   -48.56  SD  37.81  min  -255.79  max   135.45
    delta G solv   mean    19.60  SD  35.96  min  -153.77  max   218.53
    delta TOTAL    mean   -28.96  SD   4.95  min   -44.87  max   -10.22
  4zjiA:
    delta VDWAALS  mean   -50.61  SD   7.18  min   -68.87  max   -28.15
    delta EEL      mean   -10.57  SD  25.95  min  -186.18  max   128.41
    delta 1-4 EEL  mean     0.00  SD   0.00  min    -0.00  max     0.00
    delta EGB      mean    31.98  SD  25.12  min   -93.52  max   199.89
    delta ESURF    mean    -6.27  SD   0.83  min    -8.16  max    -3.85
    delta G gas    mean   -61.17  SD  27.60  min  -235.36  max    76.44
    delta G solv   mean    25.71  SD  24.94  min  -100.03  max   193.97
    delta TOTAL    mean   -35.46  SD   6.11  min   -51.72  max   -13.97
  4zjiD:
    delta VDWAALS  mean   -50.51  SD   6.84  min   -74.33  max   -28.96
    delta EEL      mean    -3.16  SD  26.54  min  -159.21  max   124.36
    delta 1-4 EEL  mean     0.00  SD   0.00  min    -0.00  max     0.00
    delta EGB      mean    25.03  SD  26.13  min   -97.95  max   176.01
    delta ESURF    mean    -5.94  SD   0.74  min    -7.83  max    -3.81
    delta G gas    mean   -53.67  SD  28.17  min  -208.08  max    78.22
    delta G solv   mean    19.08  SD  25.97  min  -103.01  max   170.45
    delta TOTAL    mean   -34.59  SD   5.85  min   -48.75  max   -17.25
  4zjjA:
    delta VDWAALS  mean   -51.44  SD   7.64  min   -78.74  max   -27.81
    delta EEL      mean    -8.57  SD  27.47  min  -153.74  max   146.03
    delta 1-4 EEL  mean     0.00  SD   0.00  min    -0.00  max     0.00
    delta EGB      mean    29.23  SD  27.24  min  -118.94  max   171.80
    delta ESURF    mean    -6.44  SD   0.90  min    -8.90  max    -3.76
    delta G gas    mean   -60.01  SD  29.60  min  -211.73  max   108.63
    delta G solv   mean    22.78  SD  26.99  min  -123.80  max   164.85
    delta TOTAL    mean   -37.22  SD   6.69  min   -57.12  max   -13.56

2. Agreement between receptors (Spearman rho of dG_GB over the 1024 compounds)
  4zloA vs 4zjiA: rho 0.531
  4zloA vs 4zjiD: rho 0.485
  4zloA vs 4zjjA: rho 0.571
  4zjiA vs 4zjiD: rho 0.494
  4zjiA vs 4zjjA: rho 0.669
  4zjiD vs 4zjjA: rho 0.477

3. dG_GB vs the docking score of the same pose (Spearman rho; a negative-negative relation gives a positive rho)
  4zloA: rho 0.446
  4zjiA: rho 0.479
  4zjiD: rho 0.447
  4zjjA: rho 0.554

4. Size confound: Spearman rho of dG_GB with heavy-atom count (dG is extensive; a strongly negative rho means large ligands score best because they are large)
  4zloA: rho -0.479
  4zjiA: rho -0.576
  4zjiD: rho -0.408
  4zjjA: rho -0.666
  mean over receptors: rho -0.664; per-heavy-atom value: rho 0.435

5. Net-charge class (compare dG only within a class; Born self-energy terms differ between charged and neutral ligands)
  charge -1: n=  35 mean dG  -27.53 SD  5.34
  charge  0: n= 976 mean dG  -34.25 SD  4.57
  charge  1: n=  13 mean dG  -37.38 SD  6.66

6. Pose in the allosteric pocket (flag of the ranking table) vs dG_GB, per receptor
  4zloA: in pocket n=891 mean -28.92 | not in pocket n=133 mean -29.21
  4zjiA: in pocket n=916 mean -35.67 | not in pocket n=108 mean -33.67
  4zjiD: in pocket n=863 mean -35.00 | not in pocket n=161 mean -32.38
  4zjjA: in pocket n=994 mean -37.33 | not in pocket n=30 mean -33.77

7. Agreement with the consensus ranking (rank_consensus_clean, cohort A only): Spearman rho
  dG_GB_mean4 vs rank_consensus_clean: rho 0.059   (a positive rho means a better consensus rank goes with a more negative dG)
  dG_GB_mean4_per_heavy_atom vs rank_consensus_clean: rho 0.086   (a positive rho means a better consensus rank goes with a more negative dG)
  dG_GB_min4 vs rank_consensus_clean: rho 0.026   (a positive rho means a better consensus rank goes with a more negative dG)
  overlap of the 50 best by consensus rank and the 50 best by mean dG_GB: 3
  overlap of the 100 best by consensus rank and the 100 best by mean dG_GB: 15
  overlap of the 200 best by consensus rank and the 200 best by mean dG_GB: 56

8. Top 15 by mean dG_GB over the four receptors (all 1024 compounds)
  ligand      chg     4zloA   4zjiA   4zjiD   4zjjA     mean rank_c cohort
  V006-9812   0       -44.0   -44.7   -48.2   -56.6    -48.4    267 A
  G907-0255   1       -44.9   -49.9   -42.3   -54.5    -47.9    660 A
  L575-0654   1       -37.5   -43.2   -45.0   -57.1    -45.7    632 A
  L459-0396   0       -33.3   -49.9   -45.6   -53.3    -45.5    102 A
  L776-0864   0       -34.0   -49.7   -43.5   -53.4    -45.1    543 A
  L776-0658   0       -37.1   -47.4   -44.8   -50.6    -45.0    570 A
  L575-0399   1       -44.3   -39.6   -44.0   -51.9    -45.0    219 A
  V022-5508   0       -32.1   -42.8   -47.6   -57.1    -44.9    491 A
  V018-4370   0       -40.3   -47.9   -40.3   -51.0    -44.9    541 A
  L774-0404   0       -41.5   -42.7   -42.6   -51.8    -44.6    346 A
  L862-0244   0       -43.1   -45.6   -36.3   -51.8    -44.2    897 A
  L112-0670   0       -37.1   -47.3   -38.3   -53.8    -44.1    321 A
  L776-0558   0       -35.7   -36.1   -47.6   -56.8    -44.0    580 A
  V029-2286   0       -39.5   -46.8   -45.4   -44.4    -44.0     92 A
  V002-7848   0       -36.9   -42.5   -48.7   -47.0    -43.8    110 A

9. Cohort B (24 V2 re-docked compounds): mean dG_GB and where they sit among all 1024 mean values
  G199-0067   mean dG   -38.2  position  211 of 1024
  G199-0607   mean dG   -36.7  position  311 of 1024
  E543-0295   mean dG   -34.3  position  502 of 1024
  F571-0001   mean dG   -33.8  position  556 of 1024
  C800-0017   mean dG   -33.1  position  605 of 1024
  A0061211    mean dG   -32.7  position  638 of 1024
  F092-0376   mean dG   -32.4  position  671 of 1024
  F092-0419   mean dG   -31.5  position  728 of 1024
  C365-0001   mean dG   -31.0  position  757 of 1024
  F092-0153   mean dG   -30.7  position  780 of 1024
  C365-0052   mean dG   -30.2  position  810 of 1024
  C766-0003   mean dG   -30.0  position  823 of 1024
  E200-0101   mean dG   -29.3  position  856 of 1024
  C766-0071   mean dG   -28.1  position  911 of 1024
  G417-0070   mean dG   -27.6  position  923 of 1024
  K284-0520   mean dG   -27.3  position  934 of 1024
  F269-0049   mean dG   -26.1  position  968 of 1024
  P163-0138   mean dG   -26.1  position  969 of 1024
  C200-7613   mean dG   -26.0  position  971 of 1024
  E200-0022   mean dG   -25.4  position  980 of 1024
  P684-3415   mean dG   -25.1  position  989 of 1024
  C200-7454   mean dG   -24.8  position  993 of 1024
  C200-7655   mean dG   -23.3  position 1006 of 1024
  C202-3661   mean dG   -20.2  position 1020 of 1024
```

## Sensitivity, determinism and controls (`05_analysis/SENSITIVITY_AND_CONTROLS_REPORT.txt`)

```
SENSITIVITY, DETERMINISM AND POSITIVE CONTROLS
All dG in kcal/mol, GB unless stated. "main" = igb=2, stage-2 backbone restraint 5 kcal/mol/A^2.

1. DETERMINISM: 100 complexes re-run from scratch (new topology, relaxation and scoring): max |difference| in dG_GB = 0.000000, mean 0.000000

2. SENSITIVITY on the 200 complexes (50 per receptor, random, cohort A): each variant vs main
   variant                        n   rho(all)  rho per receptor (4zloA 4zjiA 4zjiD 4zjjA)   mean shift  SD of shift  max|shift|  top-quartile overlap
   GB-OBC2 igb=5 (relax+score)    200   0.968    0.93 0.97 0.94 0.96                   -2.55       2.30       11.62     42/50
   stage-2 restraint 1 kcal/mol/A2 200   0.998    1.00 0.99 0.99 1.00                   -0.62       0.42        2.50     48/50
   stage-2 restraint 10 kcal/mol/A2 200   0.999    1.00 1.00 1.00 1.00                    0.30       0.19        1.13     49/50

3. GB vs PB (MMPBSA.py internal solver, indi=1, exdi=80, istrng=150 mM, inp=2 cavity+dispersion) on the same relaxed structures, n=200
   Spearman rho 0.224; mean dG_GB -34.3, mean dG_PB 22.7; PB range -10.1 .. 64.0
   4zloA: rho 0.093 (n=50)
   4zjiA: rho 0.292 (n=50)
   4zjiD: rho 0.431 (n=50)
   4zjjA: rho 0.266 (n=50)
   PB delta EPB      mean    55.8 SD  30.9
   PB delta ENPOLAR  mean   -33.1 SD   4.2
   PB delta EDISPER  mean    57.9 SD   7.5
   PB delta VDWAALS  mean   -49.2 SD   7.0
   PB delta EEL      mean    -8.7 SD  31.2
   GB delta EGB      mean    29.6 SD  30.0
   GB delta ESURF    mean    -6.1 SD   0.8

4. POSITIVE CONTROLS: the six Novartis binders (Karpov 2015; PAK1 IC50 on dephosphorylated enzyme), V2 protonation, Job-4 docking poses, identical pipeline. 24 of 24 complexes passed all gates.
   ligand   charge  IC50 nM   dG_GB 4zloA 4zjiA 4zjiD 4zjjA    mean     dG_PB mean
   NVS_c1   +1    12000.0    -45.0  -31.8  -57.5  -43.1     -44.4       3.0
   NVS_c5   +1      900.0    -32.4  -58.8  -23.7  -50.3     -41.3       9.9
   NVS_c11  +1      323.0    -31.1  -62.1  -49.0  -53.4     -48.9      23.7
   NVS_c13  +0      190.0    -38.4  -49.9  -52.8  -62.3     -50.9      13.0
   NVS_c2   +0       18.0    -35.6  -51.2  -52.6  -61.4     -50.2      11.7
   NVS_c3   +0        5.2    -35.0  -51.2  -51.9  -60.8     -49.7      12.3
   Spearman rho between pIC50 and -dG_GB (n=6; |rho| must exceed 0.89 for p<0.05, so none of these is significant):
     4zloA  -0.14
     4zjiA  +0.14
     4zjiD  -0.09
     4zjjA  +0.77
     mean   +0.71
   neutral ligands only (c13 190 nM, c2 18 nM, c3 5.2 nM): mean dG_GB NVS_c13 -50.9, NVS_c2 -50.2, NVS_c3 -49.7 -> the order of dG is NOT the same as the order of potency
```

## Second complete run: GB-OBC2 (igb=5) versus the primary GB-OBC1 (igb=2) (`09_igb5_full/COMPARISON_igb2_vs_igb5.txt`)

All 4,096 complexes and the 24 control complexes were also relaxed and scored in igb=5 and passed every gate (whole-dataset checks: `09_igb5_full/results_main_igb5/FINAL_GATES_main_igb5.txt`). The two models rank the compounds very similarly (rho 0.95-0.97) but igb=5 is on average 1.8-2.8 kcal/mol more negative and the top lists share only 32 of 50 / 71 of 100 compounds. Single compounds can differ by 12-17 kcal/mol (E734-2803). The size dependence, the weak overlap with the consensus ranking and the control result are unchanged.

```
igb=2 (GB-OBC1, primary result) versus igb=5 (GB-OBC2): all 4,096 complexes, relaxation AND scoring in the respective model. dG in kcal/mol.
Same poses, receptors, ligand parameters, restraints and gates; only igb differs (mbondi2 radii in both).

1. Per receptor: agreement of the two models over the 1,024 compounds
   receptor  rho    mean(igb5-igb2)  SD of difference  max|difference|   top-100 overlap   top-10% overlap
   4zloA   0.962      -1.82            1.64           17.25           77/100           81/102
   4zjiA   0.959      -2.81            2.05           14.66           83/100           84/102
   4zjiD   0.969      -2.08            1.96           11.94           74/100           76/102
   4zjjA   0.964      -2.82            2.45           13.83           78/100           81/102

2. Mean per-term shift (igb5 - igb2), all complexes of the receptor
   4zloA: dVDWAALS +0.15  dEEL -0.48  dEGB -1.50  dESURF +0.02  dTOTAL -1.82
   4zjiA: dVDWAALS +0.11  dEEL -0.71  dEGB -2.21  dESURF +0.00  dTOTAL -2.81
   4zjiD: dVDWAALS +0.14  dEEL -0.38  dEGB -1.85  dESURF +0.01  dTOTAL -2.08
   4zjjA: dVDWAALS +0.15  dEEL -0.58  dEGB -2.40  dESURF +0.01  dTOTAL -2.82
   (igb changes only the solvation terms EGB and ESURF directly; VDWAALS and EEL shift because the relaxed geometries differ.)

3. Where the models disagree: relation of the difference (igb5 - igb2) to ligand properties (Spearman rho)
   4zloA: with heavy-atom count -0.23; with net charge +0.16
   4zjiA: with heavy-atom count -0.25; with net charge +0.20
   4zjiD: with heavy-atom count -0.16; with net charge +0.23
   4zjjA: with heavy-atom count -0.31; with net charge +0.16
   mean difference by net charge (igb5 - igb2, over compounds and receptors):
     charge -1: n=140 mean -3.41 SD 1.47
     charge +0: n=3904 mean -2.38 SD 2.08
     charge +1: n=52 mean -0.11 SD 2.36
   ten largest differences (ligand, receptor, dG igb2, dG igb5, charge): E734-2803 4zloA -37.2/-54.5 (+0); E734-2803 4zjiA -46.1/-60.7 (+0); F379-0233 4zjjA -42.3/-56.1 (+0); F992-0224 4zjjA -39.7/-52.6 (+0); F383-0887 4zjjA -45.5/-57.7 (+0); E734-2803 4zjiD -36.4/-48.3 (+0); L776-0558 4zjjA -56.8/-68.6 (+0); E848-0501 4zjjA -56.1/-67.9 (+0); L776-0030 4zjjA -48.9/-60.6 (+0); E734-2803 4zjjA -47.4/-59.0 (+0)

4. Compound-level: mean dG over the four receptors
   Spearman rho igb2 vs igb5 (1,024 compounds): 0.953
   overlap of the 50 best compounds: 32
   overlap of the 100 best compounds: 71
   overlap of the 200 best compounds: 163
   overlap of the 500 best compounds: 452
   igb2: rho(mean dG, heavy atoms) -0.664; rho(mean dG, rank_consensus_clean, cohort A) +0.059; top-50 overlap with consensus rank 1-50: 3
   igb5: rho(mean dG, heavy atoms) -0.648; rho(mean dG, rank_consensus_clean, cohort A) +0.052; top-50 overlap with consensus rank 1-50: 6
   agreement between receptors (Spearman rho, 6 pairs): igb2 0.53 0.49 0.57 0.49 0.67 0.48 | igb5 0.54 0.48 0.59 0.52 0.71 0.50
   by net charge, mean dG over compounds and receptors: charge -1: igb2 -27.5 / igb5 -30.9; charge +0: igb2 -34.2 / igb5 -36.6; charge +1: igb2 -37.4 / igb5 -37.5

5. Top 15 by mean dG, igb5 (with the igb2 rank of the same compound)
    1. E734-2803   charge +0  igb5 -55.6  igb2 -41.8  igb2 rank 42  consensus rank 635
    2. V006-9812   charge +0  igb5 -55.0  igb2 -48.4  igb2 rank 1  consensus rank 267
    3. L776-0658   charge +0  igb5 -53.4  igb2 -45.0  igb2 rank 6  consensus rank 570
    4. L776-0558   charge +0  igb5 -53.3  igb2 -44.0  igb2 rank 13  consensus rank 580
    5. L776-0864   charge +0  igb5 -53.0  igb2 -45.1  igb2 rank 5  consensus rank 543
    6. L776-0034   charge +0  igb5 -52.6  igb2 -43.6  igb2 rank 17  consensus rank 499
    7. G907-0255   charge +1  igb5 -51.7  igb2 -47.9  igb2 rank 2  consensus rank 660
    8. L776-0339   charge +0  igb5 -51.3  igb2 -43.7  igb2 rank 16  consensus rank 380
    9. L776-0012   charge +0  igb5 -49.9  igb2 -40.1  igb2 rank 101  consensus rank 478
   10. E848-0501   charge +0  igb5 -49.6  igb2 -41.4  igb2 rank 58  consensus rank 235
   11. L707-0030   charge +0  igb5 -49.5  igb2 -41.9  igb2 rank 40  consensus rank 49
   12. V022-5508   charge +0  igb5 -49.1  igb2 -44.9  igb2 rank 8  consensus rank 491
   13. L776-0093   charge +0  igb5 -49.1  igb2 -39.8  igb2 rank 116  consensus rank 574
   14. L774-0404   charge +0  igb5 -49.0  igb2 -44.6  igb2 rank 10  consensus rank 346
   15. V018-4370   charge +0  igb5 -48.9  igb2 -44.9  igb2 rank 9  consensus rank 541

6. Controls (six Novartis binders): 24 of 24 igb5 complexes passed all gates
   ligand   IC50 nM   igb5: 4zloA 4zjiA 4zjiD 4zjjA   mean   | igb2 mean
   NVS_c1    12000.0         -49.9  -37.6  -63.2  -50.4   -50.3  |  -44.4
   NVS_c5      900.0         -36.8  -65.6  -26.1  -58.0   -46.6  |  -41.3
   NVS_c11     323.0         -36.6  -69.0  -56.3  -61.6   -55.9  |  -48.9
   NVS_c13     190.0         -40.4  -54.7  -56.5  -67.6   -54.8  |  -50.9
   NVS_c2       18.0         -37.5  -56.1  -56.3  -66.7   -54.2  |  -50.2
   NVS_c3        5.2         -36.7  -55.8  -55.8  -66.1   -53.6  |  -49.7
   Spearman rho (pIC50 vs -dG), n=6, |rho| > 0.89 needed for p<0.05: igb5 4zloA -0.37 4zjiA +0.09 4zjiD -0.37 4zjjA +0.77 mean +0.37
   neutral ligands (190, 18, 5.2 nM) mean dG igb5: NVS_c13 -54.8, NVS_c2 -54.2, NVS_c3 -53.6
```
