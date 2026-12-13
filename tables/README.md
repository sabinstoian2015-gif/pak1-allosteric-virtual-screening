# Tables without supplier identifiers

Output tables of the analysis scripts in `../scripts/revision_analysis/`; the number T01 to T16 is the order of the
analyses (the scripts write them to `OUT/tables`, see `common.py`), and the numerical checks of each table are logged
in `../checks/CHECKS.csv`. No cell of any file in this folder contains a supplier ID of a library compound (checked
against the 6,996 library identifiers: the 1,024 released catalog IDs and the 5,972 pseudonyms). The pseudonym scheme for the 5,972 library entries outside the 1,024 released compounds is described once, in the top-level `README.md` ("Library identifiers and what is not included"). `T07a_six_reference_inhibitors.csv` contains structures, but of the six
published reference inhibitors, not of library compounds.

`PAK1_review_tables_no_identifiers.xlsx` is the supplementary analysis workbook (50 sheets) built by `b22_workbook.py`; it was
checked against the library IDs in the same way.

Tables with library structures (T06, T13a, T13c, T14) are not distributed; tables with supplier
IDs and no structures are in `../tables_with_supplier_ids/`.

**Link to the manuscript.** The last column gives the table of the published Supplementary Materials (Table S1 and `Tables_S2-S15.xlsx`; a sheet can hold several sub-tables a, b, c ...) that holds the same data. The `T` numbers are the order of the analysis scripts and are kept in the file names. Sub-tables of the Supplementary Materials that are not in this folder: S2b, S6a, S6c, S10i, S13c, S15a and S15b (compound-level lists or library structures; they are part of the Supplementary Materials), and S5b, S5g and S8d (in `../tables_with_supplier_ids/`). `T01b` and `T16c` are written by the scripts but not shipped.

| file | rows | columns | table in the published Supplementary Materials |
|---|---|---|---|
| `T01_sensitivity_variants_G01-G19_R1-R4.csv` | 23 | 19 | Table S2a |
| `T02_baselines_vs_final_top200.csv` | 8 | 9 | Table S3a |
| `T02b_property_profile_of_top200_sets.csv` | 9 | 8 | Table S3b |
| `T03a_axis_distributions.csv` | 7 | 11 | Table S4a |
| `T03b_raw_descriptor_distributions.csv` | 6 | 10 | Table S4b |
| `T03c_axis_correlations_spearman.csv` | 14 | 10 | Table S4c |
| `T04a_stage1_geometric_score_variants.csv` | 9 | 7 | Table S4d |
| `T04b_final_ranking_balanced_Pgeo.csv` | 2 | 7 | Table S4e |
| `T04c_contact_vs_geometric_coverage_overlap.csv` | 7 | 6 | Table S4f |
| `T05a_pose_metric_summary.csv` | 2 | 22 | Table S5a |
| `T05c_agreement_class_crosstab_tier1.csv` | 4 | 5 | Table S5c |
| `T05c_agreement_class_crosstab_top200.csv` | 4 | 5 | Table S5d |
| `T05d_effect_of_pose_metric_on_selection.csv` | 1 | 13 | Table S5e |
| `T05e_pocket_occupancy_vs_pose_agreement_top200.csv` | 3 | 10 | Table S5f |
| `T06b_24_compounds_comparison_summary.csv` | 3 | 11 | Table S6b |
| `T07a_six_reference_inhibitors.csv` | 6 | 35 | Table S7a |
| `T07b_six_reference_potency_statistics.csv` | 3 | 9 | Table S7b |
| `T07c_six_reference_docking_enrichment.csv` | 4 | 8 | Table S7c |
| `T08a_framework_statistics.csv` | 24 | 3 | Table S8a |
| `T08b_frameworks_top200_vs_random_Tier1_subsets.csv` | 28 | 3 | Table S8b |
| `T08c_fingerprint_similarity_top200_vs_random.csv` | 3 | 3 | Table S8c |
| `T09a_charge_class_composition_and_raw_medians.csv` | 5 | 11 | Table S9a |
| `T09b_charge_correction_regression_per_receptor.csv` | 36 | 5 | Table S9b |
| `T09c_decomposition_of_raw_charge_class_differences.csv` | 8 | 16 | Table S9c |
| `T09d_charge_term_robustness_of_top200.csv` | 6 | 7 | Table S9d |
| `T09f_size_logP_dependence_before_after_correction.csv` | 4 | 6 | Table S9e |
| `T10b_custom_SMARTS_rules_as_implemented.csv` | 35 | 4 | Table S10a |
| `T10c_alert_counts_library_Tier1_top200.csv` | 3 | 19 | Table S10b |
| `T10d_tier_definitions_and_counts.csv` | 3 | 8 | Table S10c |
| `T10e_CAUTION_composition_in_top200.csv` | 5 | 2 | Table S10d |
| `T10f_logP_by_calculation_and_population.csv` | 3 | 7 | Table S10e |
| `T10g_logP_provenance_by_use.csv` | 5 | 4 | Table S10f |
| `T10h_Table1_descriptors_RDKit_vs_manuscript_DataWarrior.csv` | 12 | 11 | Table S10g |
| `T10i_top200_vs_library_descriptors_RDKit.csv` | 5 | 3 | Table S10h |
| `T11a_docking_regression_coefficients.csv` | 6 | 7 | Table S11a |
| `T11b_docking_standardization_constants.csv` | 4 | 3 | Table S11b |
| `T12a_receptors_docking_box_and_file_hashes.csv` | 4 | 25 | Table S11c |
| `T12b_unmodified_Gln413_receptor_files_not_used_for_screening.csv` | 2 | 5 | Table S11d |
| `T12c_receptor_superposition_onto_4zloA.csv` | 4 | 17 | Table S11e |
| `T12d_cross_docking_RMSD_matrix_table2.csv` | 4 | 5 | Table S12a |
| `T13b_final_top200_DEIDENTIFIED_for_supplement.csv` | 200 | 27 | Table S1 |
| `T13d_suggested_first_test_panel_DEIDENTIFIED.csv` | 20 | 28 | Table S14a |
| `T15a_geometric_axes_vs_similarity_to_references_Tier1.csv` | 8 | 6 | Table S12b |
| `T15b_similarity_to_references_by_selection.csv` | 7 | 7 | Table S12c |
| `T15c_pocket_occupancy_and_anchor_profile.csv` | 3 | 8 | Table S12d |
| `T16a_Gln413Ala_sensitivity_summary.csv` | 20 | 3 | Table S13a |
| `T16b_Gln413Ala_sensitivity_reference_compounds.csv` | 6 | 5 | Table S13b |
