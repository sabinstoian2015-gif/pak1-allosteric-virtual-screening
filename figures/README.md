# Figures

Figures of the manuscript and where their files are (the full map of tables and figures is in the top-level `README.md`).

| manuscript figure | folder or file here |
|---|---|
| Figure 3 (docking-score correction) | `combined_docking_size_correction_and_mmgbsa/Fig1_docking_size_correction.pdf/.png` (script `make_figs_combined.py`) |
| Figure 4 (MM-GBSA correction) | `combined_docking_size_correction_and_mmgbsa/Fig2_mmgbsa_residualisation.pdf/.png` |
| Figure 6 (structures of the 15 best-ranked compounds) | `figure5_top15_structures/` (the folder name is from the earlier draft, in which this was Figure 5) |
| Figure 7 (two predicted poses) | `figure6_inputs/` (inputs: receptor and pose files of the two panels; the folder name is from the earlier draft, in which this was Figure 6) |

Figures 1, 2 and 5 are not in this folder: Figure 1 is in `../scripts/figure1_workflow_chart/`; Figure 2 (receptor superposition) and Figure 5 (frameworks) have no script in this repository, and their numbers are in `../tables/` (T12c, T08).

The other two folders, `manuscript_figures_scripts_and_pdfs/` and `residualisation_consensus_scoring_and_mmgbsa/`, hold earlier working versions of the correction and selection figures, with their own numbering (Fig1, Fig2, ...). They are not figures of the current manuscript. They are kept because the numbers printed in them are recorded in `manuscript_figures_scripts_and_pdfs/figure_numbers.txt` and by the scripts that make them.
