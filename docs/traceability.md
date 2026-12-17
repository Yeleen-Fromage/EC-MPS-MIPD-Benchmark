# Traceability: where each result of the article is produced

All files are written to `outputs/run_<date>_<time>/` (`tables/`, `figures/`, `audit_checks/`,
`development/`, `legacy/`). Method labels are those of the output tables.

| Result in the article | Script | Output file | Rows / columns |
|---|---|---|---|
| Flowchart: 1,294 occasions, 111 flat profiles excluded | 03 | `TableS1_TRIPOD_Eligibility_Flowchart.csv` | Eligibility |
| Flat profiles: AUC of excluded occasions | 13 | `audit_checks/R03_AUC_excluded_occasions.csv` | AUC_logdown |
| Table 1 (development vs held-out) | 03 | `Table1_Complete_Demographics.csv` (demographics), `Table1_Cohort_Characteristics.csv` (hub, AUC) | Train_Riche_806, Test_Riche_203 |
| Share of Lyon hub in 8-h schedules, hub/assay confounding | 12 | `audit_predictions/Audit_Individual_Predictions_Master.csv` | Center_Hub, ASSAY |
| Table 2 (S12 parameters, RSE) | 04 | `Table2_S12_Frozen_Population_Parameters.csv`, `Table2b_S12_Parameters_SE_RSE_FIM_linearisation.csv` | all |
| pcVPC and NPDE (hold-out) | 04 | `TableS2_S12_HoldOut_pcVPC_NPDE_by_TimeBin.csv`, `Figure2_S12_HoldOut_pcVPC_NPDE.*` | by time bin |
| Reference error, truncation at 8 h / 6 h (12.0% / 20.3%) | 05 | `TableS3a_Reference_Truncation_Error_Development.csv` | rRMSE_pct, out20_pct |
| Oracle floor 9.8%, 12.5–15.3%, 20.1% at 40.6% noise; NCA bias | 05 | `TableS3_Reference_NCA_Bias_Noise_Grid.csv` | Oracle_vs_LogDown_rRMSE, NCA_vs_True_Med_pct |
| Table 3 (all approaches, 3 schedules) | 12 | `Table3_Master_Comparison_HoldOut_Primary.csv` | Schedule × Method |
| Three-class agreement, kappa, major errors | 12 | `Table4_Clinical_Classification_3Classes.csv` | Acc3_pct, Weighted_Kappa, Err_Maj_pct |
| FB vs MAP-BE, FB vs ML (Table 4) | 12 | `Table4_Paired_TOST_FB_Median.csv`, `Table4c_Paired_Additional_Comparisons.csv` | Diff_rRMSE_IC95, TOST |
| Equivalence margins 1.5 / 2.5 / 3.5 | 12 | `Table4b_TOST_Margin_Sensitivity.csv` | |
| Hybrid vs FB on the same schedule | 12 | `Table4c_Paired_Additional_Comparisons.csv` | "Hyb_lamMin - FB_Med" |
| FB (5 samples) and hybrid vs full-profile FB | 12 | `TableS16_Paired_Bootstrap_and_TOST.csv` | first two rows |
| FB vs MAP-BE on observed AUC0–8h (6 schedules) | 09 | `TableS6_Observed_AUC08_FB_vs_MAP.csv` | Diff_rRMSE_IC95 |
| Sampler diagnostics (MCMC 1.3–7.9%, R-hat) | 09 | `TableS4_FullBayes_ESS_MCMC_Rhat.csv` | pct_MCMC, MCMC_Rhat_max |
| Three-seed stability (median 0.9%, max 5.5%) | 09 | `TableS4b_FullBayes_3Seed_Stability.csv` | |
| CL/F shrinkage | 09 | `TableS5_CL_Shrinkage_by_Schedule.csv` | |
| Exact vs nominal times (15.23% vs 15.29%) | 09 | `TableS7_Exact_vs_Nominal_Timing.csv` | |
| Hybrid: non-zero predictors, correction factors, clipping | 10 / 12 | `TableS8_Hybrid_Corrections_and_Clipping.csv`, `TableS9_Hybrid_Deployable_Coefficients_TRIPOD.csv`, `TableS10_Hybrid_Bootstrap_Stability_Top15.csv` | |
| Hybrid development rule (GO/NO-GO) and alpha | dev 08 | `development/hybrid_selection/02_CV10_train_bootstrap_GO_NOGO.csv`, `04_alpha_selected_on_training.csv` | |
| Alternative reference without C0 closure | 12 | `TableS13_Master_Comparison_NoC0_ExpTail.csv` | |
| Linear trapezoidal reference | 12 | `TableS13b_Master_Comparison_Linear_Trapezoidal.csv` | |
| Profiles sampled beyond 9 h | 12 | `TableS15_Complete_Profiles_gt9h_Pooled_and_Split.csv` | Subset "3_HoldOut_gt9h" |
| Binary classifiers (AUROC, NPV, calibration) | 11 | `TableS11_Binary_ML_Classifiers_Discrimination_Calibration.csv` | |
| ML training variability (10 repetitions) | 11 | `TableS12_ML_10Rep_Training_Variability.csv` | Config × Algo |
| 180-mg dose decisions, CrI coverage and single-class share | 12 | `TableS17_Empirical_180mg_Dosing_Simulation.csv` | |
| Subgroups (children, cyclosporine, hub, assay, sex known) | 12 | `TableS18_Subgroup_Stratifications.csv` | |
| Calibration slopes | 12 | `TableS14_Calibration_Slopes.csv` | |
| Figures 3 and 4 | 12 | `Figure3_*`, `Figure4_*` | |
| Permutation importance of sampling times (8 h first) | dev 07 | `development/ml/step3_LSS_optimisation/S3_Volet1_time_importance_permutation.csv` | |
| Algorithm comparison on simulated data (SVM chosen) | dev 07 | `development/ml/step2_algorithm_selection/S2_algo_comparison_CV10_and_Test25.csv` | |
| Earlier sampler (3,000 draws), 15 frozen LSS | legacy 14 | `legacy/step4B_external_Bayes_vs_ML/S4B_Table5_Benchmark_Ref_5pts_and_0246h.csv` | |

## Supplementary items of the manuscript (v3, 16 December 2026)

Produced by `analysis/supplementary/supplementary_items.R` (figures and Table S2) in
`outputs/run_<date>/supplementary/`; the file `Supplementary_index.csv` lists every file written.
Figure 2 of the main text: `analysis/supplementary/figure2_reference_sensitivity.R`.
Supplementary Tables S1-S7 assembled into Excel workbooks (one sheet per part, labels harmonized): `analysis/supplementary/supplementary_tables.R` -> `supplementary/Supplementary_Tables_S1-S7.xlsx` and `Supplementary_Table_S1.xlsx` ... `S7.xlsx`.

| Manuscript item | Run files |
|---|---|
| Table S1 | `TableS1_TRIPOD_Eligibility_Flowchart.csv` |
| Table S2 | `supplementary/TableS2_*.csv` (+ `.xlsx`), from development scripts 06, 07, 08 |
| Table S3 | `TableS4`, `TableS4b`, `TableS5`, `TableS6_Observed_AUC08`, `TableS7`, `TableS16`, `legacy/step4B.../S4B_Table5...` |
| Table S4 | `TableS8`, `TableS9`, `TableS10` |
| Table S5 | `TableS11`, `TableS12` |
| Table S6 | `TableS17_Empirical_180mg_Dosing_Simulation.csv` |
| Table S7 | `TableS13`, `TableS13b`, `TableS15` (test-set rows, Subset `3_HoldOut_gt9h`) |
| Figure S1 | `supplementary/FigureS1_Reference_error.*` (from `TableS3`, `TableS3a`) |
| Figure S2 | `figures/Figure2_S12_HoldOut_pcVPC_NPDE.*` (copied as `supplementary/FigureS2_...`) |
| Figure S3 | `supplementary/FigureS3_Agreement_BlandAltman_0-2-4-6-8h.*` |
| Figure S4 | `supplementary/FigureS4_Primary_vs_complete_profiles_gt9h.*` (test set only) |
| Figure S5 | `supplementary/FigureS5_Subgroups.*` (from `TableS18`) |
