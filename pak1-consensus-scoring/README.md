# PAK1 allosteric pocket: consensus scoring of a docked library

Scripts that score and rank 6,996 library compounds for the dibenzodiazepine (Novartis) allosteric pocket of PAK1.
Four receptor models are used, one per crystal chain: 4ZLO (chain A), 4ZJI (chains B and D, D with Gln413 changed to
Ala) and 4ZJJ (chain A). The labels used in the code, the files and the tables (`4zloA`, `4zjiA`, `4zjiD`, `4zjjA`)
are explained under "Receptor labels"; the label `4zjiA` is chain B of 4ZJI.

The ranking is a way to prioritise compounds whose docked poses look like the crystallographic ones. It is not a
potency ranking. For the six known binders of this pocket the score does not follow measured potency, and it was
not tested against actives and decoys, because only dibenzodiazepines are known for this site.

## Receptor labels

| label in code, files and tables | PDB entry, chain | crystal ligand that defines the box | prepared receptor (PDB / PDBQT) | residue offset | name in the manuscript |
|---|---|---|---|---|---|
| `4zloA` | 4ZLO, chain A | 4PV | `4zloAdockprep.pdb` / `4zloA_receptor_H.pdbqt` | 248 | 4ZLO-A |
| `4zjiA` | 4ZJI, **chain B** | 4OQ | `4zjiAdockprep.pdb` / `4zjiA_receptor_H.pdbqt` | 246 | 4ZJI-B |
| `4zjiD` | 4ZJI, chain D, Gln413 changed to Ala | 4OQ | `4zjiDdockprepglnchangedtoala.pdb` / `4zjiD_Gln413Ala_receptor_H.pdbqt` | 246 | 4ZJI-D |
| `4zjjA` | 4ZJJ, chain A | 4OR | `4zjjAdockprep.pdb` / `4zjjA_receptor_H.pdbqt` | 246 | 4ZJJ-A |

Model residue number + offset = residue number in 4ZLO numbering (`config.py`, `RESIDUE_OFFSET`). Each receptor is the
crystal chain with its missing loops completed (SWISS-MODEL), prepared with Dock Prep in ChimeraX.

## What is computed

**Stage 1, three families** (`06_consensus.py`). Each family is turned into a percentile among the 5,011 clean
("tier 1") compounds; the score is the lowest of the three.

| family | input | source |
|---|---|---|
| docking, `p_dock` | best Z-score of the Uni-Dock/Vina energy over the four receptors, minus a quadratic fit on heavy atoms and logP | `01_dock.py` |
| contacts, `p_cont` | mean over the receptors of how many of 8 reference residues (Lys299, Glu315, Met319, Val328, Met344, Thr406, Asp407, Phe408) PLIP finds in contact | `02_plip.py` |
| pose, `p_geo` | mean of four percentiles: conserved-residue contacts, receptors with the pose in the crystal pocket, receptors whose poses agree within 2 A, receptors with a Glu315 anchor | `04_`, `05_` |

`p_cons = min(p_dock, p_cont, p_geo)`. Tier 1 excludes compounds flagged HIGH_RISK for the ADP-Glo read-out
(`03_assay_flags.py`), compounds above 500 Da, and compounds with a doubtful protonation state.

**Stage 2, MM-GBSA as a fourth family** (`07_mmgbsa/`, `08_final_ranking.py`). The 1,000 best tier-1 compounds of
stage 1 (and 24 compounds that were re-docked, see below) were relaxed and scored by single-point MM-GBSA on each receptor.
The energy is corrected per receptor for heavy atoms, logP and net charge, converted to a percentile inside the
charge class, and put on the same interval as the other families:

```
p_gbsa  = C + (1 - C) * p_within          C = lowest stage-1 score of the scored set (0.503)
p_final = min(p_dock, p_cont, p_geo, p_gbsa)
```

Only the 1,000 scored compounds are re-ordered. The other tier-1 compounds keep their stage-1 rank below them.
The rule is described in the docstring of `08_final_ranking.py`; `results/final_ranking.csv` is its output.

## Layout

```
scripts/
  config.py               receptors, box centres, Vina settings, residue numbering
  01_dock.py              Uni-Dock on several GPUs
  02_plip.py              PLIP on the top pose of every compound and receptor
  03_assay_flags.py       ADP-Glo interference alerts and verdict
  04_pose_descriptors.py  distance to the crystal ligand, Glu315 anchor, contacts, Vina score of the top pose
  05_pose_agreement.py    pose agreement between receptors; also writes the receptor-to-4zloA transforms
  06_consensus.py         stage 1
  07_mmgbsa/              pose export, ligand and receptor preparation, relaxation + MM-GBSA, collection
  08_final_ranking.py     stage 2
data/protonation_flags.csv   input of the tier definition
results/final_ranking.csv    final ranking of all 6,996 compounds
results/mmgbsa_correction_fit.csv   the four per-receptor energy corrections
tests/check_reference.py     compares a new ranking with results/final_ranking.csv
```

## Running it

Python 3.13 with the packages pinned in `requirements.txt` (`numpy`, `pandas`, `rdkit`; `pip install -r requirements.txt`).
`requirements-rdkit2023.txt` is the alternative with the RDKit release cited as reference [21] of the manuscript (2023.09.6), which needs
Python 3.12 and NumPy 1.26. Uni-Dock 1.1.0, PLIP 3.0.1 (Open Babel 3.1.0), AmberTools 26.0 (MMPBSA.py 14.0) and
pmemd.cuda from Amber 26 are needed for the steps that call them and are not installable with pip. `$X` below are local
paths.

```bash
cd scripts
python 03_assay_flags.py $PARENTS flags.csv
python 01_dock.py --ligands $LIG_PDBQT --receptors $RECEPTOR_PDBQT --out poses --unidock $UNIDOCK --gpus 8
python 02_plip.py --poses poses --receptors $RECEPTOR_PDB --ids ids.txt --out plip
python 04_pose_descriptors.py poses $CRYSTAL descriptors.csv 8
python 05_pose_agreement.py poses $CRYSTAL pairs.csv agreement.csv 8 transform.json
python 06_consensus.py --descriptors descriptors.csv --agreement agreement.csv --plip plip_interactions.csv \
       --parents $PARENTS --assay-flags flags.csv --protonation ../data/protonation_flags.csv --out stage1.csv

# MM-GBSA of the 1,000 best compounds (+ re-docked ones); cohort_manifest.csv lists them, see 07_mmgbsa/export_poses.py
python 07_mmgbsa/export_poses.py --manifest cohort_manifest.csv --poses poses --transform transform.json --out work/inputs/subset_poses.sdf
bash 07_mmgbsa/run_all.sh work          # results/all_complexes_main.csv inside work

python 08_final_ranking.py --consensus stage1.csv --descriptors descriptors.csv \
       --energies work/results/all_complexes_main.csv --manifest cohort_manifest.csv --out final.csv
python ../tests/check_reference.py final.csv ../results/final_ranking.csv
```

In the shipped tables `ligand_id` is the ChemDiv catalog ID for the 1,024 compounds that were MM-GBSA-rescored (1,000) or re-docked (24), and a pseudonym for the other 5,972 library entries. The pseudonym scheme for the 5,972 library entries outside the 1,024 released compounds is described once, in the top-level `README.md` ("Library identifiers and what is not included"). Ties in the ranking are broken by `ligand_id`.

`$PARENTS` is a CSV with `ligand_id`, `parent_neutral_smiles` and `mw`. `$CRYSTAL` holds `<receptor>_protein.pdb` and
`<receptor>_ligand_crystal.pdb` for the four structures. `cohort_manifest.csv` has `ligand_id`, `cohort` (starts with
`A` for the 1,000 scored tier-1 compounds, anything else for re-docked ones), `smiles_docked_state` and
`net_charge_docked_state`. The work directory for `run_all.sh` also needs `inputs/` with the four dock-prep receptor
PDBs (see the header of that script); `AMBER_TOOLS` and `PMEMD_HOME` must be set.

## What is not in this repository

* Ligand preparation: 3D conformers (DataWarrior), one protonation state per compound from MolGpKa at pH 7.4, MMFF
  hydrogens, conversion to PDBQT with Open Babel. The protonation audit that produced `data/protonation_flags.csv`
  (borderline pKa, forced protonation, implausible state) is part of that work.
* Receptor preparation (Dock Prep hydrogens, Gln413Ala in 4ZJI chain D, PDBQT conversion).
* The robustness analyses, the six-binder comparison, the statistics and the figures of the manuscript.

In the full release (`pak1-allosteric-virtual-screening`) the prepared receptors, the receptor preparation records, the constants of the corrections,
the scripts of the ligand preparation and of the run as they were written (`scripts/as_run/`), the analysis and figure
scripts and the redocking files are in separate folders next to this one; see the README at its top level.

## Docking and MM-GBSA settings

Uni-Dock 1.1.0, Vina scoring, 25 A cubic boxes, exhaustiveness 16, 9 modes, seed 42; only the top model is used.
Residue numbers are reported in 4ZLO numbering (the models are offset by 246 or 248, `config.py`).

MM-GBSA: Amber ff14SB receptors, GAFF2 ligands with AM1-BCC charges, two-stage minimisation in GB-OBC1
(igb=2, 0.15 M salt) with the backbone restrained, then `MMPBSA.py` on the single relaxed structure
(single-trajectory approximation, LCPO surface term, no entropy). A complex counts only if the pose is inside the
crystal pocket: centroid within 3.5 A of the crystal ligand and at least half of its heavy atoms covered within 2.0 A.

## Re-docked compounds

24 compounds were docked again after their protonation state was corrected. Their rows replace the original ones
(descriptors, PLIP, Vina scores). Pass the descriptor table of the first docking run as `--descriptors-ref` to
`06_consensus.py`, so that the Z-score means and SDs and the size/logP fit stay those of the full first run and
no other compound moves.

## How this was checked

The stages were rerun on the stored data and compared with the frozen tables of the ranking:

| step | compared with | result |
|---|---|---|
| `03_assay_flags.py` | assay-flag table, 6,996 compounds | identical (verdict, alert sum, categories, logP) |
| `04_`, `05_` | descriptor and agreement tables, the 6,972 compounds that were not re-docked (27,888 poses) | identical (differences below 1e-13) |
| `06_consensus.py` | stage-1 ranking, 6,996 compounds | all percentiles, scores, ranks, tiers and limiting families identical |
| `08_final_ranking.py` | final ranking, 6,996 compounds | all ranks, scores and limiting families identical |
| `02_plip.py` | stored PLIP table, 8 compounds (12 complexes) | the same 68 interactions |
| `07_mmgbsa/export_poses.py`, `prepare_ligands.py` | pose SDF of the original run, 29 compounds (116 poses) | same coordinates and molecules, all preparation gates passed |

`01_dock.py` and the Amber steps of `07_mmgbsa/` (`parametrize_ligand.sh`, `prepare_receptors.sh`, `run_complex.py`,
`collect.py`) need a GPU node and Amber and were not rerun for this repository. They are the scripts of the original
runs with machine paths replaced by arguments or environment variables; the PB option of `run_complex.py`, which was
only used for a side comparison, was removed.

### Re-run with the pinned versions

The three Python-only stages were re-run on the stored data of the study (6,996 compounds) with two package sets:
(A) `requirements.txt` (Python 3.13.18, numpy 2.5.3, pandas 3.0.5, rdkit 2026.9.1) and (B) `requirements-rdkit2023.txt`
(Python 3.12.3, numpy 1.26.4, pandas 2.2.3, rdkit 2023.9.6). `03_assay_flags.py` was in addition run with RDKit
2025.9.6 and 2026.9.3. The stage-1 and stage-2 inputs, a script that repeats the runs (`run_reproduction.sh`) and the
frozen tables to compare with are in `../reproduce/` of the full release.

| step | compared with | result (sets A and B) |
|---|---|---|
| `03_assay_flags.py --selftest` | its built-in positive and negative cases | PASS |
| `03_assay_flags.py`, 6,996 parent structures | stored verdict, alert sum, categories and logP | 0 differences; the flag tables of the four RDKit versions are byte-identical |
| `06_consensus.py` | frozen stage-1 ranking | 0 differences in tier, rank, limiting family, `p_dock`, `p_cont`, `p_geo`, `p_cons` and the inputs of the three families; 5,011 compounds in tier 1 |
| `08_final_ranking.py`, `tests/check_reference.py` | `results/final_ranking.csv` | OK: `rank_stage1`, `rank_final`, `p_dock`, `p_cont`, `p_geo`, `p_stage1`, `p_gbsa`, `p_final` (to 1e-12) and `limiting_family` have 0 differences in all 6,996 compounds; C = 0.503093194971 |
| `08_final_ranking.py --model-fit-out` | `results/mmgbsa_correction_fit.csv` | byte-identical |

The other columns of `final_ranking.csv` were compared separately: they are identical except for the printed z-scores (`gbsa_z_4zloA`, `gbsa_z_4zjiA`, `gbsa_z_4zjiD`, `gbsa_z_4zjjA`), which differ by at most 1e-11 (one unit of the last printed digit) in up to 27 compounds per column, depending on the NumPy/pandas build. Ranks and scores are not affected.

## References

* Karpov et al., ACS Med. Chem. Lett. 2015, 6, 776 (dibenzodiazepine PAK1 inhibitors, reference contact residues)
* Trott and Olson, J. Comput. Chem. 2010, 31, 455 (AutoDock Vina); Yu et al., J. Chem. Theory Comput. 2023, 19, 3336 (Uni-Dock)
* Adasme et al., Nucleic Acids Res. 2021, 49, W530 (PLIP)
* Pan et al., J. Chem. Inf. Model. 2021, 61, 3159 (MolGpKa)
