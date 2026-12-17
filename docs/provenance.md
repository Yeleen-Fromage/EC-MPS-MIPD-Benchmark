# Provenance of the code

The scripts were assembled from five analysis notebooks. Function bodies and computations are copied
verbatim; only input/output paths, file-writing calls (no-overwrite wrappers) and console display were
adapted. Every other change is listed at the bottom of this page.

| Original notebook | Chunk / section | Script |
|---|---|---|
| Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd | core utilities, NCA, metrics, S12 engine | `R/io_utils.R`, `R/nca.R`, `R/metrics.R`, `R/s12_engine.R` |
| idem | section 1 (cohorts, flowchart, Table 1) | `analysis/03_cohorts_and_table1.R` |
| idem | section 2 (pcVPC, NPDE) | `analysis/04_s12_parameters_and_qualification.R` |
| idem | section 3 (reference NCA bias, noise grid) | `analysis/05_reference_uncertainty.R` (part B) |
| idem | section 4 (Bayesian engine, published models) | `R/bayes_s12.R`, `R/published_models.R`, `analysis/09_bayesian_estimation.R` |
| idem | section 5 (hybrid) | `R/hybrid.R`, `analysis/09` (training runs), `analysis/10_hybrid_final.R` |
| idem | section 6 (pure ML) | `R/ml.R`, `analysis/11_pure_ml_final.R` |
| idem | section 7 (master tables, figures) | `analysis/12_comparisons_tables_figures.R` |
| Audit_Claude.Rmd | R-03 to R-07 | `analysis/13_audit_checks.R` |
| idem | R-08 | `analysis/12_comparisons_tables_figures.R` (end) |
| myfo_nov_26_nouveau_modele.Rmd | data preparation v2, v3, v4 | `analysis/development/01_dev_data_preparation.R` |
| idem | structural model writer + S12 estimation | `analysis/development/02_dev_s12_estimation_monolix.R` |
| idem | screening of 36 candidate schedules | `analysis/development/06_dev_schedule_screening.R` |
| idem | hybrid 10-fold CV, GO/NO-GO, alpha selection | `analysis/development/08_dev_hybrid_selection.R` |
| idem | diagnostic 1 (truncation of complete profiles) | `analysis/05_reference_uncertainty.R` (part A) |
| idem | Table 1 complete demographics (YF2) | `analysis/03_cohorts_and_table1.R` (section 1.5) |
| ML_MYFO_NOV_26.Rmd | steps 1-3 (simulations, algorithms, LSS) | `analysis/development/07_dev_ml_simulation_selection.R` |
| idem | steps 4A-4B (first held-out evaluation) | `analysis/legacy/14_legacy_earlier_sampler_15LSS.R` |
| Rep_reviewers_pre_CPT.Rmd | revision rounds 1-3 | not included (superseded by the Benchmarking notebook) |

Not included: the exploratory model-building chunks of `myfo_nov_26_nouveau_modele.Rmd` (structural and
covariate model selection, phases 1-8 and models S1-S11), and the 80/20 split / pre-split exclusion code,
which was not part of these notebooks.

## Changes with respect to the notebooks

* `show_table()` / `afficher_bloc()` print to the console instead of `knitr::kable()` (display only).
* `analysis/09`: the top-level `on.exit(stopCluster(cl))` was removed (under `source()` it closes the cluster
  immediately); the cluster is stopped at the end of the script.
* `analysis/11`: `REGENERATE_SIMULATIONS` is a switch (the notebook used "mrgsolve is installed");
  the frozen LSS object is read from `F_FROZEN_LSS_RDS` (or from the re-run development step).
* `analysis/12`: the linear-trapezoidal master table, computed but not saved in the notebook, is exported;
  three paired comparisons used in the article were added with the same function and seed
  (hybrid vs FB on 0-2-4-6-8 h and 0-2-4-8 h; FB vs MAP-BE on 0-2-4-6 h).
* `analysis/13`, R-05: raw covariates are read from `pre_work_train.csv` (the notebook looked for them in
  the v4 file, where they are absent).
* `development/07`, step 3: `clusterSetRNGStream(cl, 2026)` added so that parallel XGBoost runs are seeded.
* Development scripts run inside `local()` so that their helper functions cannot mask the shared library.
