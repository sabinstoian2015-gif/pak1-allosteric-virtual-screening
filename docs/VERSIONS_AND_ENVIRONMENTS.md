# Software versions and where each one was recorded

## Versions stated in the manuscript (Methods, revision 3.3)

| software | version | used for |
|---|---|---|
| RDKit | the version pinned in the requirements files (reference [21] of the manuscript cites release 2023.09.6) | largest fragment, neutralization, PAINS / Brenk / NIH catalogs, frameworks, atom-mapped RMSD |
| Open Babel | 3.1.0 | conversion of the receptors (and ligands) to PDBQT |
| Uni-Dock | 1.1.0 | docking (Vina scoring, 25 A boxes, exhaustiveness 16, 9 modes, seed 42) |
| PLIP | 3.0.1 | contacts (`--nohydro --nofix`) |
| MMPBSA.py | 14.0 | single-point GB energies (AmberTools 26, pmemd.cuda of Amber 26) |
| pandas / SciPy (NumPy 2.5.3 in the requirements files) | 3.0.5 / 1.18.1 | data handling, least squares, Spearman correlations, hypergeometric tests |
| MolGpKa | commit 4dc835219baad18c2e705274ac54d49597703966 | pKa at pH 7.4 |

ChimeraX (Dock Prep, Gln413Ala) and DataWarrior (conformers, descriptors) are cited in the manuscript without a version.

## Other records in this repository

| record | content |
|---|---|
| `mmgbsa_job5/ENVIRONMENT_RECORD.txt` (15 Oct 2026) | Ubuntu 24.04.4 LTS, NVIDIA GeForce RTX 4060 Ti (16 GB), driver 595.71.05, CUDA 12.8, gcc 13.3.0; Python 3.12.3 with RDKit 2026.09.1 and NumPy 2.5.4; AmberTools 26 with MMPBSA.py 14.0; pmemd26 built with CUDA |
| manuscript reference 29 | RDKit 2026.09.1 documentation of the filter catalogs (accessed 25 September 2026) |
| `scripts/revision_analysis/requirements-analysis.txt` | the packages of the environment in which the revision analyses were run (Python 3.13.18; RDKit 2026.9.3 when the file was written) |

## Environments tested for this release (8 December 2026)

Each environment was installed from scratch with `uv pip install` on Linux x86-64.

| environment | Python | numpy | pandas | rdkit | what was run |
|---|---|---|---|---|---|
| `requirements.txt` | 3.13.18 | 2.5.3 | 3.0.5 | 2026.9.1 | `03_assay_flags.py` on 6,996 parent structures; `reproduce/run_reproduction.sh` |
| `requirements-rdkit2023.txt` | 3.12.3 | 1.26.4 | 2.2.3 | 2023.9.6 | `reproduce/run_reproduction.sh`; in a second install of the same versions: `03_assay_flags.py` on 6,996 parent structures, `06_consensus.py`, `08_final_ranking.py`, `tests/check_reference.py` |
| RDKit 2025 | 3.13.18 | 2.5.3 | 3.0.5 | 2025.9.6 | `03_assay_flags.py` on 6,996 parent structures, `06_consensus.py`, `08_final_ranking.py`, `tests/check_reference.py` |
| RDKit 2026.9.3 | 3.13.18 | 2.5.3 | 3.0.5 | 2026.9.3 | the same four steps |
| Methods combination | 3.12.3 | 2.5.3 | 3.0.5 | 2023.9.6 | `03_assay_flags.py --selftest` and `03_assay_flags.py` on 6,996 parent structures; three small RDKit calls (see below) |
| `requirements-analysis.txt` | 3.13.18 | 2.5.3 | 3.0.5 | 2026.9.3 | install; every module of the file imported; `scripts/revision_analysis/run_revision_analysis_from_repo.sh` (next section) |

Results:

* **Ligand flags** (`03_assay_flags.py`, 6,996 compounds): the output tables of all five RDKit installs (2023.9.6 with
  NumPy 1.26.4, 2023.9.6 with NumPy 2.5.3, 2025.9.6, 2026.9.1, 2026.9.3) are byte-identical (MD5
  923ef202cb298d73ae6a0f27316649e2), and equal the stored verdict, alert sum, categories and logP of every compound.
  The self-test passes in each of them.
* **Stage 1** (`06_consensus.py`): the three tables written with RDKit-independent code on the two Python versions are
  byte-identical (MD5 98d0e9151dc49b278fab32812945bb6b) and equal the frozen stage-1 table (tolerance 1e-9).
* **Stage 2** (`08_final_ranking.py`): `rank_stage1`, `rank_final`, `p_dock`, `p_cont`, `p_geo`, `p_stage1`, `p_gbsa`,
  `p_final` and `limiting_family` equal the shipped `results/final_ranking.csv` in all 6,996 compounds
  (`tests/check_reference.py`: 0 differences; scores to 1e-12). The four printed z-score columns `gbsa_z_*` differ by at
  most 1e-11 (the last printed digit) in up to 27 compounds per column, depending on the NumPy/pandas build; no other
  column differs.
* **MM-GBSA correction fit** (`08_final_ranking.py --model-fit-out`): byte-identical to `results/mmgbsa_correction_fit.csv`
  in the three environments in which it was written (RDKit 2023.9.6 with NumPy 1.26.4, RDKit 2025.9.6, RDKit 2026.9.3).

## Re-run from the finished repository (8 December 2026)

All 913 files of the repository at that time matched their SHA-256 values in a separate copy, and the runs below used only
the files of that copy. Each environment was a fresh `python -m venv` followed by `pip install`.

| environment | script | result | time |
|---|---|---|---|
| `requirements.txt` (Python 3.13.18, numpy 2.5.3, pandas 3.0.5, rdkit 2026.9.1) | `reproduce/run_reproduction.sh` | exit status 0; 25 lines `0 differences`; correction fit identical in every cell; final line `OK` | 3.5 s |
| the default interpreter (same versions, rdkit 2026.9.3) | `reproduce/run_reproduction.sh` | the same; the four output tables are byte-identical to those of the line above | 3.6 s |
| `requirements-rdkit2023.txt` (Python 3.12.3, numpy 1.26.4, pandas 2.2.3, rdkit 2023.9.6) | `reproduce/run_reproduction.sh` | exit status 0; 25 lines `0 differences`; `stage1.csv`, the correction fit and `selftest.txt` byte-identical to those of the first line; `final.csv` differs from it only in the printed `gbsa_z_*` columns, by at most 1e-11 | 3.3 s |
| `requirements-analysis.txt` (Python 3.13.18, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, rdkit 2026.9.3, matplotlib 3.11.2, pillow 12.3.0, openpyxl 3.1.5, python-docx 1.2.0) | `scripts/revision_analysis/run_revision_analysis_from_repo.sh` | 28 of 28 expected tables byte-identical; 442 checks of the eight scripts that complete, no failure, equal to the corresponding rows of `checks/CHECKS.csv`; `RESULT: OK` | 30 s |
| numpy 2.5.3, pandas 3.0.5, scipy 1.18.1 only | the same helper | `b4_six_binders.py` imports RDKit and stops without it; the helper checks for RDKit before it starts, and lists every table that is missing (25 of 28 regenerated in this environment) | |

The 25 lines `0 differences` are the 9 of `tests/check_reference.py` (ranks, p values and limiting family of the final ranking)
and the 16 of `reproduce/compare_outputs.py` (stage 1). With one input file removed or one shipped table changed by one byte in a scratch copy, the helper ends with `RESULT: NOT OK` and exit status 1.

## The RDKit version

Section 2.1 of the manuscript names no RDKit version; it states that the version is the one tested and pinned in the requirements files of this repository, and Section 2.7 lists the three files (`requirements.txt`, `pak1-consensus-scoring/requirements.txt`, `scripts/revision_analysis/requirements-analysis.txt`). Reference [21] cites the RDKit 2023_09_6 release. That release was built against NumPy 1.x, so it is not a supported pair with NumPy 2.5.3, the NumPy of the other two files. Both combinations are therefore provided: root `requirements.txt` (RDKit 2023.9.6, NumPy 1.26.4, Python 3.12) and the files with RDKit 2026.9.x (NumPy 2.5.3, Python 3.13).
Tested on Python 3.12.3 (RDKit 2023.09.6 has no wheel for Python 3.13):

* `from rdkit import Chem` completes but first prints the NumPy 1.x/2.x incompatibility message with a traceback;
* `03_assay_flags.py` runs (exit status 0, same message at the top of its output) and writes the table that is
  byte-identical to the other four RDKit installs; parsing, `Descriptors.MolLogP` and the PAINS / Brenk / NIH filter
  catalogs work;
* converting a fingerprint to a NumPy array (`DataStructs.ConvertToNumpyArray`) crashed the interpreter with a
  segmentation fault.

For the flag stage the choice of RDKit release therefore does not change any result. Which RDKit release produced the
original run is not recorded in this repository. The revision analyses that use RDKit (frameworks, descriptors,
atom-mapped RMSD) ran with RDKit 2026.09.x and were not repeated with RDKit 2023.09.6.
