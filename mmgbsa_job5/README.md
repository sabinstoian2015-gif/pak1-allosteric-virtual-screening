# PAK1 allosteric pocket - single-point MM-GBSA of the top-1000 consensus compounds on four receptors

**What was calculated.** For 1,024 compounds (the 1,000 best tier-1 compounds of `ranking_consensus.csv` by `rank_consensus_clean`, plus the 24 compounds that the V2 protonation workflow changed and re-docked) on each of the four receptors (4zloA, 4zjiA, 4zjiD [Gln413Ala], 4zjjA) = **4,096 complexes**. Each docked pose (Uni-Dock/Vina model 1, the pose behind the ranking) was relaxed with `pmemd.cuda` (Amber26, GB implicit solvent) and scored with a **single-point MM-GBSA** (`MMPBSA.py`, one relaxed structure per complex). Every energy term that makes up the binding energy is saved.

**What the number is, and is not.**
`dG = G(complex) - G(receptor) - G(ligand)`, all three taken from the same relaxed complex structure (single-trajectory approximation), so the bonded terms cancel exactly. It contains **no entropy term**, no explicit water, one conformer of one protonation state per compound. It is an *enthalpy-like, size-dependent rescoring energy*, not a binding free energy and not a potency prediction. It is referred to as `dG_GB(no -T*dS)` or `MM-GBSA score`. Compare compounds within one receptor and within one net-charge class (section 7).

---

## 1. Results at a glance (all from the files in `01_results_main` and `05_analysis`)

* 4,096 of 4,096 complexes passed every hard gate; all 1,024 compounds are scored on all four receptors; whole-dataset consistency checks passed (`01_results_main/FINAL_GATES_main.txt`).
* Reproducibility: 100 complexes re-run from scratch gave identical dG (max difference 0.000000 kcal/mol).
* dG_GB (kcal/mol) by receptor (median [min, max]): 4zloA -28.8 [-44.9, -10.2]; 4zjiA -35.6 [-51.7, -14.0]; 4zjiD -34.4 [-48.7, -17.3]; 4zjjA -37.3 [-57.1, -13.6].
* Relaxation was small: largest backbone RMSD 0.10 A, largest ligand heavy-atom RMSD 0.88 A.
* Agreement between receptors (Spearman rho of dG over the 1,024 compounds): 0.48 (4zjiD vs 4zjjA) to 0.67 (4zjiA vs 4zjjA); 4zjiD agrees least with the others.
* **Size dependence is strong**: rho(mean dG, heavy-atom count) = -0.66. Large ligands score better partly because they are large.
* **Weak overlap with the consensus ranking**: rho(mean dG, rank_consensus_clean) = 0.06; of the 50 best by consensus rank and the 50 best by mean dG only 3 coincide (15 of 100, 56 of 200). MM-GBSA is therefore a largely independent second opinion here, not a confirmation of the docking+contacts ranking.
* **Positive controls (six Novartis binders)**: see section 6. The score does not reproduce the potency order within the neutral compounds.
* **A second, complete run with GB-OBC2 (igb=5) is in `09_igb5_full`** (4,096 + 24 complexes, all gates passed). It ranks the compounds very similarly to the primary igb=2 run (Spearman rho 0.96-0.97 per receptor, 0.95 on the compound means) but is on average 1.8-2.8 kcal/mol more negative; the same 32 of the 50 and 71 of the 100 best compounds are shared. Primary result = igb=2 (reason in 4.7); igb=5 is the alternative.
* **GB and PB disagree strongly** (rank correlation 0.22 on 200 complexes; section 6): the ranking depends on the solvent model.

Full numbers: `05_analysis/ANALYSIS_REPORT.txt`, `05_analysis/SENSITIVITY_AND_CONTROLS_REPORT.txt`, and `REPORT.md`.

## 2. Folder map

| path | content |
|---|---|
| `README.md` | this file: workflow, justification of every choice, limitations, reproduction |
| `REPORT.md` | results narrative with tables and the figures of merit |
| `01_results_main/all_complexes_main.csv` | **one row per complex (4,096)**: status, relaxation metrics, and every energy term for complex / receptor / ligand / delta (GB) |
| `01_results_main/deltaG_main.csv` | dG_GB on the four receptors per compound |
| `01_results_main/gates_main.csv` | every gate of every complex (pass/fail/hard/detail), 130 k rows |
| `01_results_main/FINAL_GATES_main.txt`, `collect_report_main.txt` | whole-dataset checks |
| `05_analysis/MMGBSA_master_per_pose.csv` | the 4,096 poses with the ranking fields (rank, p_cons, tier, pose_in_pocket, Vina score, ...) next to all energies |
| `05_analysis/MMGBSA_per_compound_summary.csv` | per compound: dG on the 4 receptors, mean, min, ranks, per-heavy-atom value, charge, pocket flags |
| `05_analysis/*.txt` | analysis and sensitivity reports |
| `06_sensitivity/` | tables of the sensitivity / repeat runs (igb=5, restraint weights, PB, repeat) |
| `07_controls/` | tables of the six Novartis positive controls (GB and PB) |
| `09_igb5_full/` | **second full run with GB-OBC2 (igb=5)**: relaxation and scoring in igb=5 for all 4,096 complexes and the 24 control complexes: `results_main_igb5/` (same table layout as `01_results_main`, columns `GB_*` now mean igb=5), `results_controls_igb5/`, `COMPARISON_igb2_vs_igb5.txt`, `MMGBSA_per_compound_igb2_vs_igb5.csv` (both models side by side, ranks, charge, size), run logs |
| `08_complexes_archives/` | five archives with SHA-256 in `PAK1_MMGBSA_all_tarballs.sha256` (checked after download): `PAK1_MMGBSA_complexes_main.tar.gz` (igb=2 main run, per complex: topology, final restart, `min*.in/out`, `gb.in`, `GB_FINAL.dat`, `GB_energies.csv`, tleap input, `result.json`), `PAK1_MMGBSA_igb5_complexes.tar.gz` (same for the igb=5 run), `PAK1_MMGBSA_complexes_sensitivity_repeat_pilot.tar.gz` (sens_igb5, sens_wt1, sens_wt10, sens_pb, repeat, pilot runs), `PAK1_MMGBSA_controls_igb2_igb5_complexes.tar.gz` (Novartis controls, igb=2 and igb=5, with PB for igb=2), `PAK1_MMGBSA_ligands.tar.gz` (ligand SDF/mol2/frcmod/sqm output, receptor PDB/prmtop) |
| `02_scripts/` | every script that produced the data (section 8) |
| `03_logs/`, `04_inputs_record/` | run logs; SHA-256 of the inputs; the cohort manifest |
| `ENVIRONMENT_RECORD.txt` | OS, GPU, compilers, Amber and Python versions |

This folder lives at `<PROJECT_ROOT>\PAK1_JOB5_MMGBSA_top1000_4receptors`.

## 3. Inputs and provenance

| input | source | check |
|---|---|---|
| compound list and ranking | `job4alternate ranking consensus V2 protonation/ranking_consensus.csv` | cohort A = `rank_consensus_clean` 1..1000 (asserted: exactly the integers 1..1000, cutoff p_cons 0.5031); cohort B = the 24 rows with `protonation_v2_update` (20 tier 2, 4 tier 3: C800-0017, P684-3415, P163-0138, C202-3661). Cohort B is **not** part of the "clean" ranking. |
| docked poses (4 per compound) | `job4alternate ranking consensus V2 protonation all poses 4 receptors/*.sdf` (Uni-Dock v1.1.0, Vina scoring, exhaustiveness 16, seed 42, 25 A boxes, model 1) | 4,096 records parsed; heavy atoms only, in the **4zloA frame** |
| frame transform | `receptor_to_4zloA_transform.json` | **independent check**: each of the 4,096 poses returned to its native receptor frame (`X = R^T (X' - t)`) was compared with model 1 of the original docking pdbqt (`vina_poses.tar.gz`, or the V2 redock files for cohort B): maximum deviation 0.00009 A (`02_scripts/00_verify_frames_local.py`) |
| receptors | `dockprep/*dockprep.pdb` (SWISS-MODEL model + ChimeraX Dock Prep hydrogens; 4zjiD = `4zjiDdockprepglnchangedtoala.pdb`) | coordinates of every docking-PDBQT atom are identical (0.000 A) to the PDB used here, and the PDBQT SHA-256 equal the Job 4 protein-QC record (`7e34cc5e / 97327d59 / 567659fd / c0c1e50a`). SHA-256 of the PDBs used: `04_inputs_record/SHA256SUMS.txt` |
| protonation | the V2 docked state of the ranking (`smiles_docked_state`, `net_charge_docked_state`) | **not re-decided here**. Gate: formal charge of each pose = `net_charge_docked_state`; formula after adding hydrogens = formula of the SMILES |

## 4. Workflow, with the reason for every step

**4.1 Which pose.** Model 1 of the Uni-Dock run on each receptor, because that is the pose the ranking's contact and geometry columns describe. All four receptors are scored for every compound (not only the best-scoring receptor) so that receptor-to-receptor consistency can be reported; the four receptor models differ in the position of the N-terminal lobe (core C-alpha fit to 4zloA: RMSD 0.88-0.89 A), and Vina raw scores are not comparable between receptors without a Z-score. Poses are used whether or not the ranking table marks them `pose_in_pocket`; the flag is carried in the output so that rows can be filtered (section 7).

**4.2 Receptors.** The docking PDBs are used as they are, only `HIS -> HIE` (checked: all three His of every model carry HE2 only), so the protonation states chosen for docking (Asp/Glu charged, Lys charged, Cys thiol, His HE2, charged termini) are the ones scored. `tleap`, `leaprc.protein.ff14SB`, radii `mbondi2`. ff14SB is chosen (Maier 2015) because it is the standard Amber protein field in MM-GBSA practice and it is the field used in most published MM-GBSA work known to the authors (not systematically checked); ff19SB was not used because, as far as the authors know, it is intended for use with the OPC water model and not with a GB model (reasoning of the authors). Net charges: -8 (4zloA), -6 (4zjiA), -6 (4zjiD), -9 (4zjjA); atom counts of the topologies equal the PDB atom counts (4644, 4533, 4559, 4595), nothing added or removed. One benign tleap notice in 4zjjA: a 1.46 A H...H close contact from Dock Prep, relaxed by the minimisation. 4zjiD keeps the Gln413 -> Ala truncation used in docking (earlier measurements: it changes 30 % of the top 200 of the ensemble ranking, so treat 4zjiD as the least reliable receptor).

**4.3 Ligands.** Hydrogens added with RDKit (`AddHs`, geometric placement) from the formal charges of the ranking's docked state. GAFF2 atom types, AM1-BCC charges (`antechamber -c bcc`, `sqm`, Jakalian 2000/2002; Wang 2004) computed **once per ligand** on the 4zloA pose and reused for the other three poses, so ligand parameters are identical in all four receptors. `sqm` must report "Calculation Completed"; the sum of the charges must equal the net charge within 0.02 (the largest correction actually needed was 0.006 e, mean 0.0015 e; it is spread evenly over the atoms so the total is an exact integer). `parmchk2` supplies missing parameters. GAFF/AM1-BCC is the standard small-molecule combination for MM-GBSA rescoring (Hou 2011b used it); it is not a quantum-accurate description of urea/halogen systems (no sigma-hole is modelled, so a C-Br/Cl...O=C(Thr406) halogen bond is represented only by van der Waals and point charges).

**4.4 Complex topology.** `combine {receptor ligand}` in one tleap session with `set default PBradii mbondi2`. Gates: errors/missing parameters/added atoms in the tleap log; atoms complex = receptor + ligand; charge complex = receptor + ligand and integers; first atoms of the complex topology = the receptor topology.

**4.5 Placement gates before relaxation.** Ligand in contact with the receptor (>= 10 receptor heavy atoms within 4.5 A; a frame error gives ~0), no heavy-atom overlap < 1.5 A (hard), < 2.2 A (soft). An earlier burial threshold (>= 50 % of ligand atoms buried) was **removed**: it failed all 20 pilot complexes and carried no information (the native docking poses have the same sparse contacts); a continuous column `docked_mean_neighbors_per_ligand_atom` is recorded instead.

**4.6 Relaxation (`pmemd.cuda_SPFP`, Amber26, RTX 4060 Ti).** Two energy minimisations in the same GB model that scores the complex (igb=2, 0.15 M salt, no cut-off):
* stage 1 (<= 1500 steps, 500 steepest descent then conjugate gradient, stop at RMS gradient 0.02): all heavy atoms of protein and ligand restrained at 10 kcal/mol/A^2, hydrogens free. Reason: the hydrogens were added geometrically and must be relaxed before anything else moves.
* stage 2 (<= 5000 steps, stop at RMS 0.05): only the protein backbone (N, CA, C, O) restrained at 5 kcal/mol/A^2; side chains and ligand free. Reason: removes the side-chain and ligand clashes that come from docking into a rigid receptor while keeping the DFG-out/alphaC arrangement of the model.
Why minimisation and not MD: Sun 2014 (series paper 5) found that rescoring minimised structures worked as well as MD snapshots for docking-pose rescoring on three kinases; explicit-solvent relaxation of 4,096 complexes was beyond the budget. Why the same GB model for relaxation and scoring: the structure is at a minimum of the function that is then evaluated. Convergence is stopped at a gradient criterion (`drms`), because an earlier run without it took extra conjugate-gradient steps after convergence and a polar hydrogen collapsed onto a negative atom (energy -1.2e9); the gate `energy never below -30,000 kcal/mol` now catches this, and all 4,096 complexes pass it. `pmemd.cuda` was validated against `sander` on the same relaxed structure: double precision agrees to 4 decimals (EGB -4429.2962 in both), single precision (used for the minimisation) differs by 0.007 kcal/mol in EGB. Run-to-run: bit-identical (100 complexes).

**4.7 Scoring.** `MMPBSA.py` (Miller 2012), `&gb igb=2, saltcon=0.150, surften=0.0072, surfoff=0` on a one-frame trajectory of the relaxed complex; receptor and ligand are taken from the same structure (single trajectory), so BOND/ANGLE/DIHED/1-4 terms cancel exactly in dG (gate: < 0.01 kcal/mol; typically 1e-13). GB model = Onufriev-Bashford-Case OBC1 (igb=2, `mbondi2`): Hou 2011b found OBC1 the best of the GB models they tested for ranking docking poses (igb=5 performed worse than HCT and OBC1 at every dielectric); Hou 2011a found it the best for ranking affinities. Non-polar term: LCPO surface area times 0.0072 kcal/mol/A^2 (Weiser 1999). The solute dielectric is fixed at 1: **the `&gb` namelist of `MMPBSA.py` in AmberTools 26 has no solute-dielectric variable for sander-type GB (igb 1,2,5,7,8); `epsin/epsout` exist only in the GBNSR6 block (checked in `MMPBSA_mods/input_parser.py`)**, whereas Hou 2011b found a dielectric of 2 gave the best top-1 pose success. This is a real limitation of the available tool, not a choice.
Topology of receptor and ligand for `MMPBSA.py`: built in the same tleap session. In **6 of 4,096 complexes** (4 of ligand F107-1144; 2 of V006-1123) the lone ligand and the ligand inside the complex received slightly different torsion/improper lists from tleap, so the bonded terms did not cancel (0.02-0.31 kcal/mol). The gate caught this; for these complexes the receptor and ligand topologies were stripped from the complex topology with `ante-MMPBSA.py` (the Amber-documented route), which makes the bonded terms cancel (1e-13) and moved dG of F107-1144/4zjiA from -43.68 to -43.37. `result.json` of each complex records `topology_mode`; complexes finished before this field existed (1,693) passed the same cancellation gate by the older route. The cause of the tleap difference was not identified.
The GB energy computed by `MMPBSA.py`'s own routine (`mmpbsa_py_energy`) differs from `sander` by 0.12 kcal/mol (0.003 %) on the complex EGB of the test complex; this mostly cancels in dG and is not corrected.

**4.8 No entropy.** Not computed (normal-mode entropy on 4,096 relaxed single structures is not meaningful). Genheden & Ryde 2015 list ignored conformational entropy among the crude approximations of the method.

## 5. Gates (every one is stored per complex in `gates_main.csv`)

Hard (a failure excludes the complex and is reported): G1 inputs exist; G2 topologies built; G3 tleap log clean; G4 atom bookkeeping; G5 charges integer and additive; G6 ligand charge = docked-state charge; G7 receptor atoms first in complex; G8 ligand in contact; G9 overlap < 1.5 A; G11/11b stage energies finite and never below -30,000; G12 energy decreased; G13 stage-1 RMS < 5, stage-2 RMS < 0.5; G14 coordinates finite; G15 backbone RMSD < 0.8 A; G16 ligand RMSD < 2.5 A and centroid shift < 2 A; G17 relaxed min distance >= 2.2 A; G18 trajectory written; G19 MMPBSA finished; G20 energy blocks present; G21 all finite; G22 each delta = complex - receptor - ligand; G23 bonded terms cancel; G24 gas/solvation/total are the sums of their parts; G25 |dG| < 500. Soft: G9b contact < 2.2 A. Whole dataset (`10_final_checks.py`): no duplicates, rows = manifest x 4, finite, sums, charge bookkeeping, relaxation limits, all four receptors per compound.
Nothing was loosened to make a complex pass. Two thresholds were changed during development and both changes are documented above (G8 burial; the `drms` convergence criterion) plus one fallback (topology).

## 6. Controls, sensitivity, reproducibility

All of this is in `05_analysis/SENSITIVITY_AND_CONTROLS_REPORT.txt` (numbers below copied from it).

**6.1 Determinism.** 100 complexes (25 per receptor, random, seed 20261015) were re-run from scratch (new tleap build, relaxation, scoring): maximum difference in dG_GB 0.000000 kcal/mol. A second set (200 complexes, `--pb` run) reproduced the main GB values with maximum difference 0.000000 as well.

**6.2 Sensitivity to protocol choices** (200 complexes, 50 per receptor, cohort A, same complexes in every variant):

| variant vs main | rho (all 200) | rho per receptor (4zloA / 4zjiA / 4zjiD / 4zjjA) | mean shift | max abs shift | same top quartile |
|---|---|---|---|---|---|
| GB-OBC2 (igb=5) for relaxation and scoring | 0.968 | 0.93 / 0.97 / 0.94 / 0.96 | -2.55 | 11.6 | 42 of 50 |
| stage-2 backbone restraint 1 kcal/mol/A2 (main: 5) | 0.998 | 1.00 / 0.99 / 0.99 / 1.00 | -0.62 | 2.5 | 48 of 50 |
| stage-2 backbone restraint 10 kcal/mol/A2 | 0.999 | 1.00 / 1.00 / 1.00 / 1.00 | +0.30 | 1.1 | 49 of 50 |

Reading: the ranking is insensitive to the restraint weight (the ranking cannot be attributed to that arbitrary choice) and fairly robust to OBC1 vs OBC2, although OBC2 shifts dG by -2.6 kcal/mol on average and by up to 11.6 for single complexes. Not tested: other force fields (ff19SB), other charge models, other relaxation protocols (MD, explicit water), the solute dielectric (not adjustable, section 4.7), different poses (only model 1 was used).

**6.3 GB versus PB** (same 200 relaxed structures; `MMPBSA.py` internal PB solver, `indi=1, exdi=80, istrng=150 mM, inp=2` cavity + dispersion, `radiopt=0, fillratio=4`, default `cavity_surften=0.0378, cavity_offset=-0.5692`; radii from the topology = mbondi2): **Spearman rho between dG_GB and dG_PB = 0.22** (0.09 on 4zloA, 0.29 on 4zjiA, 0.43 on 4zjiD, 0.27 on 4zjjA); mean dG_GB -34.3, mean dG_PB +22.7 (range -10 to +64). In PB the polar solvation term (mean +55.8) is only partly offset by the non-polar terms (cavity -33.1, dispersion +57.9). The two solvent models therefore rank the compounds very differently. The PB calculation was not tuned or convergence-tested (grid spacing was the default), and no claim is made that PB is right or wrong; Hou 2011a/b found GB-OBC1 more successful than PB for ranking in their sets. The honest statement is: **the MM-GBSA ranking depends on the solvent model; it is a GB-OBC1 ranking.** The PB values are in `06_sensitivity/results_sens_pb/` (PB_* columns) for the 200 complexes only.

**6.4 Positive controls: six Novartis binders** (Karpov 2015; V2 protonation, same Uni-Dock settings as the library, same pipeline; 24 of 24 complexes passed all gates). IC50 values (dephosphorylated PAK1) are those of the project's compound table and were not re-checked against the paper.

| ligand | charge | IC50 nM | dG_GB 4zloA | 4zjiA | 4zjiD | 4zjjA | mean | dG_PB mean |
|---|---|---|---|---|---|---|---|---|
| c1 | +1 | 12000 | -45.0 | -31.8 | -57.5 | -43.1 | -44.4 | 3.0 |
| c5 | +1 | 900 | -32.4 | -58.8 | -23.7 | -50.3 | -41.3 | 9.9 |
| c11 | +1 | 323 | -31.1 | -62.1 | -49.0 | -53.4 | -48.9 | 23.7 |
| c13 | 0 | 190 | -38.4 | -49.9 | -52.8 | -62.3 | -50.9 | 13.0 |
| c2 | 0 | 18 | -35.6 | -51.2 | -52.6 | -61.4 | -50.2 | 11.7 |
| c3 | 0 | 5.2 | -35.0 | -51.2 | -51.9 | -60.8 | -49.7 | 12.3 |

Spearman rho (pIC50 vs -dG_GB, n = 6; |rho| must exceed 0.89 for p < 0.05): 4zloA -0.14, 4zjiA +0.14, 4zjiD -0.09, 4zjjA +0.77, mean over receptors +0.71. **None is significant.** The mean-over-receptors value is partly a charge effect (the three weakest compounds are +1 and the three strongest are neutral); within the neutral compounds (190, 18, 5.2 nM) dG_GB (-50.9, -50.2, -49.7) runs opposite to potency and the differences (about 1 kcal/mol) are smaller than the shifts caused by protocol changes in 6.2. Conclusion: with these six compounds the protocol neither validates nor refutes itself; it **cannot be shown to rank potency**, which agrees with the earlier native-complex MM-PBSA test (`PAK1_JOB4_PROTONATION_V2/native_mmpbsa`), where the energies also did not rank by potency.

**6.5 Full second run with igb=5 (GB-OBC2)**, `09_igb5_full/COMPARISON_igb2_vs_igb5.txt`. Same poses, ligand parameters, restraints and gates; relaxation and scoring both in igb=5 (mbondi2 radii in both models). 4,096 of 4,096 complexes and 24 of 24 controls passed all gates.

| receptor | rho igb2 vs igb5 | mean shift igb5-igb2 (kcal/mol) | max abs shift | top-100 shared |
|---|---|---|---|---|
| 4zloA | 0.962 | -1.82 | 17.3 | 77 |
| 4zjiA | 0.959 | -2.81 | 14.7 | 83 |
| 4zjiD | 0.969 | -2.08 | 11.9 | 74 |
| 4zjjA | 0.964 | -2.82 | 13.8 | 78 |

Compound level (mean over receptors): rho 0.953; shared among the best 50 / 100 / 200 / 500 compounds: 32 / 71 / 163 / 452. The shift is almost entirely in the polar-solvation term (mean dEGB -1.5 to -2.4 kcal/mol; dVDWAALS +0.1; dEEL -0.4 to -0.7). The difference is larger for neutral (-2.4) and anionic (-3.4) ligands than for cations (-0.1), so igb=5 compresses the gap between charge classes (mean dG by class, igb2 / igb5: -27.5 / -30.9 for charge -1; -34.2 / -36.6 for neutral; -37.4 / -37.5 for +1). The compounds that move most are single compounds: **E734-2803** is 12-17 kcal/mol more negative in igb=5 on all four receptors (mean -55.6, rank 1 in igb=5, rank 42 in igb=2; also a 4-SD outlier on 4zloA in igb=5) - inspect it before using it; its consensus rank is 635. Conclusions that do **not** change with igb: size dependence (rho of mean dG with heavy-atom count -0.66 igb2, -0.65 igb5); weak relation to the consensus rank (rho 0.06 / 0.05; of the 50 best by consensus rank, 3 are among the 50 best by igb2 and 6 by igb5); receptor-to-receptor agreement (0.48-0.67 igb2, 0.48-0.71 igb5). Controls in igb=5: the three neutral binders again come out in the wrong order (c13 -54.8, c2 -54.2, c3 -53.6 for 190, 18, 5.2 nM); the correlation with potency over the six is +0.37 (mean over receptors; igb2 +0.71), per receptor -0.37 / +0.09 / -0.37 / +0.77 (4zloA / 4zjiA / 4zjiD / 4zjjA), none significant (n = 6). The weakest binder c1 (12 uM) scores best of all six on 4zjiD in both models (igb2 -57.5, igb5 -63.2) although it is 5th of 6 in the receptor mean (igb2 -44.4, igb5 -50.3); a single receptor can therefore put the weakest compound on top. So igb=5 neither rescues nor worsens the lack of potency discrimination, and igb=2 vs igb=5 is not what limits the method here. The structure archive of the igb=5 run is `08_complexes_archives/PAK1_MMGBSA_igb5_complexes.tar.gz` (its SHA-256 is also in `09_igb5_full/PAK1_MMGBSA_igb5_tarballs.sha256`).

## 7. How to use the numbers, and anticipated questions

* **Within a receptor and within a net-charge class.** Charged ligands carry large Born self-energy terms: mean dG is -27.5 (charge -1, 35 compounds), -34.3 (neutral, 976), -37.4 (charge +1, 13). Do not rank across classes. 95.5 % of cohort A (955 of 1,000) is neutral.
* **Size.** dG is extensive. `MMGBSA_per_compound_summary.csv` has the per-heavy-atom value, but it is size-biased the other way (rho +0.44 with heavy-atom count). Neither is size-neutral; use both or a size-matched comparison.
* **Pose location.** `pose_in_pocket` (ranking table) is carried in the master table; 432 of the 4,096 poses (10.5 %: 133 on 4zloA, 108 on 4zjiA, 161 on 4zjiD, 30 on 4zjjA) are marked not in pocket. Filter on it, and on `n_receptors_in_pocket`, before choosing compounds for the allosteric pocket.
* **4zjiD** is the least reliable receptor (Gln413 truncated; lowest agreement with the others). Prefer compounds that score well on >= 2 receptors (`rank_dG_GB_*` columns).
* **Cohort B** (24 V2 compounds) was scored identically but is outside the clean ranking; 4 of them are tier 3.
* **Absolute values.** Do not compare with experiment or with other programs: single structure, no entropy, solute dielectric 1, GB-OBC1, AM1-BCC/GAFF2.
* **No explicit water anywhere** (docking receptors are protein only; relaxation and scoring are implicit-solvent). The crystal structures do contain waters that bridge the ligand and the protein (`05_analysis/CRYSTAL_BRIDGING_WATERS.txt`, distance criterion 3.5 A, checked by the authors): in 4ZJI one water links ligand N1 to Asp407 in every chain; in 4ZJJ two waters link the urea carbonyl O to Lys299 NZ in chains A and B, one water links N1 to Asp407 in chain A, and waters link ligand N2 to the Glu315 backbone O in all four chains; the 4ZLO fragment (4PV) has none within 3.5 A. GB cannot represent such waters, so compounds whose polar groups rely on a bridging water are probably scored too weakly and compounds that contact Lys299/Asp407 directly are probably favoured. This is a systematic, receptor- and pose-independent omission, not noise, and its size was **not measured**. Because no explicit solvent was ever stripped, the "unsatisfied dipole after stripping waters" artefact of explicit-solvent MM-GBSA does not occur here. Possible test: keep the conserved bridging waters (transferred from the crystal structures) in the receptor and rescore the controls and the top compounds with and without them.
* The GB and PB results differ (section 6); say which model every statement refers to.

## 8. Reproduction

Order (instance paths used): `01_prep_ligands.py inputs WORK` -> `03_prep_receptors.sh WORK` -> `02_param_ligand.sh <id> WORK` (per ligand) -> `run_complex.py <id> <receptor> WORK --tag main` (per complex; sensitivity runs use `--igb 5`, `--stage2-wt 1.0|10.0`, `--pb`) -> `07_collect.py WORK main OUT` -> `10_final_checks.py` -> `11_analysis.py JOB5` -> `12_sensitivity.py JOB5`. `08_make_controls.py` builds the control inputs; `09_select_sensitivity.py` selects the 200/100 complexes (seed 20261015); `post_run.sh`, `rerun_sens.sh` chain them; `00_verify_frames_local.py` and `mk_subset.py` (local) built and verified the pose subset. Software: `ENVIRONMENT_RECORD.txt` (Amber/AmberTools 26 from the separately downloaded tarballs, pmemd26 built from source with CUDA 12.8, gcc 13.3, for compute capability 8.9, plus the other architectures Amber 26 targets with CUDA 12.8; RDKit 2026.09.1; MMPBSA.py 14.0).
Licence: the pmemd26 source is under an academic Amber licence; it was copied only to the rented instance for building and is not part of this folder.

## 9. Limitations and edge cases of the run

* **GB model.** igb=2 (GB-OBC1) is the primary model, chosen from the cited benchmark (Hou 2011b). A complete second run with igb=5 for all 4,096 complexes is in `09_igb5_full` (section 6.5), and a 200-complex comparison is in section 6.2.
* **Relaxation convergence.** Stage 1 is stopped by a gradient criterion (`drms`), and a gate rejects any energy below -30,000 kcal/mol; without the criterion one early run collapsed to an unphysical energy (section 4.6).
* **Placement gate.** A burial threshold on the docked pose was replaced by a continuous contact column, because it rejected correct inputs; the pose frame was verified independently for all 4,096 poses (section 4.5).
* **Topology.** For 2 ligands (6 complexes) tleap gave the lone ligand and the ligand in the complex different torsion lists; the receptor and ligand topologies were stripped from the complex topology with `ante-MMPBSA.py` (section 4.7).
* **Sensitivity runs.** Three of the five sensitivity runs initially produced no output (a shell-quoting error in the post-processing script) and were repeated; only complete runs enter the tables.
