# Benchmarking four model-informed precision dosing approaches for enteric-coated mycophenolate sodium

Analysis code for the article *Machine learning or classical pharmacometrics for precision dosing?
The case of enteric-coated mycophenolate sodium* (Fromage Y. et al., submitted to
*Clinical Pharmacology & Therapeutics*).

> **Naming.** The local population model is called **PSS-2G** (periodic steady-state, double-gamma model)
> in the article. In the code, file names and method labels it keeps its development name **S12**.

The pipeline compares, on the same held-out patients, sampling times and noncompartmental reference:

1. **MAP-BE**: locally calibrated population model S12 and three published, non-recalibrated models
   (de Winter et al. 2008; Chen et al. 2019; Fromage et al. 2025);
2. **Full Bayesian estimation** with S12 (defensive Student-t importance sampling, 12,000 draws,
   four-chain MCMC fallback when the effective sample size is below 100);
3. **Hybrid residual correction** (Destere et al. 2022): penalised regression of the residual error of
   the full Bayesian estimate;
4. **Pure machine learning** (Sayadi et al. 2026): SVM and XGBoost trained on 6,000 profiles simulated
   from four population models, with ablations (S12 only, leave-S12-out, realistic noise, real data).

> **Data.** The pseudonymised patient data are not distributed with this code (data-protection rules).
> They are available from the corresponding author upon reasonable request and appropriate approvals.
> `tests/` contains a generator of **synthetic** data with the same structure, which lets anyone check
> that the pipeline runs (results on synthetic data have no scientific meaning).

---

## 1. Quick start

```r
# 1. In a NEW R session, with the repository root as working directory
file.copy("config/config_template.R", "config/config.R")
# 2. Edit config/config.R (paths to your data, output folder, switches)
# 3. Run everything
source("run_all.R")
```

Each script runs in its own fresh R process (`Rscript`), so the run does not depend on the RStudio console
or on the content of the session; the console shows one line per script and the full output of each script
is written to `logs/<script>.log`. All results are written to a new folder `outputs/run_<date>_<time>/`
(tables, figures, logs, R objects).
On the authors' data, `analysis/99_compare_with_frozen.R` then compares every table, cell by cell, with the
results saved by the original notebooks.

### Test with synthetic data (no real data needed)

```r
source("tests/make_synthetic_data.R")              # writes tests/synthetic_data/
file.copy("tests/config_synthetic.R", "config/config.R", overwrite = TRUE)
source("analysis/development/01_dev_data_preparation.R")   # creates the v4 dataset in the run folder
# copy outputs_synthetic/run_*/development/data_preparation/pre_work_train_v4_mono.csv
# to tests/synthetic_data/, restart R, then:
source("run_all.R")
```

On synthetic data, the main evaluation runs in about 10 minutes, and two consecutive runs produce
identical tables.

### Supplementary items and Figure 2

With the repository root as working directory, after `run_all.R`:

```r
source("analysis/supplementary/figure2_reference_sensitivity.R")  # Figure 2 of the article
source("analysis/supplementary/supplementary_items.R")            # Table S2 and Figures S1-S5
source("analysis/supplementary/supplementary_tables.R")           # Tables S1-S7 as Excel workbooks
```

They read the most recent `outputs/run_*` folder (or the folder given in `RUN_DIR`) and write to its
`supplementary/` and `figures/` subfolders, without overwriting anything. Table S2 uses the outputs of
the development scripts 06-08: they are taken from the run folder, otherwise from `DIR_WORK`, otherwise
the scripts can be re-run (switches `RUN_DEV_*` and `RUN_MISSING_DEV`).

### Package versions

The package versions used for the article are recorded in `renv.lock` and in `docs/sessionInfo.txt`.
Restore them with `renv::restore(exclude = "lixoftConnectors")`: `lixoftConnectors` is installed with
Monolix (needed only to re-estimate the population model) and is not available from CRAN.

## 2. Output safety

The pipeline **cannot modify existing files**:

* input files are only read;
* every file is written through `R/00_safety.R`, which refuses any path outside the current run folder;
* a new run folder is created at each run, and the pipeline stops if `OUT_ROOT` is located inside an
  input folder or inside the folder of previous results;
* within a resumed run (`RESUME_RUN_DIR`), an existing file is kept and the new version receives a suffix.

## 3. Requirements

* R ≥ 4.3 with `tidyverse`, `kernlab`, `xgboost`, `glmnet`, `patchwork` (and `conflicted`, recommended);
* `mrgsolve` to regenerate the simulated training profiles (`REGENERATE_SIMULATIONS = TRUE`);
* development steps only: `tidymodels`, `doParallel`, `ranger`, `earth` (ML development) and
  Monolix with `lixoftConnectors` (re-estimation of S12).

Use `renv` to record the exact package versions (`renv::init(); renv::snapshot()`) and commit `renv.lock`.
The versions used for the article are listed in `sessionInfo.txt` of each run folder.

## 4. Structure

```
config/config_template.R          paths and switches (copy to config/config.R, which is git-ignored)
run_all.R                         runs all scripts in order, in a fresh session
R/                                function library (verbatim from the analysis notebooks)
  00_safety.R                     run folder, no-overwrite writers, logs
  io_utils.R, nca.R, metrics.R    input helpers, reference AUC, metrics and paired bootstrap / TOST
  s12_engine.R                    exact analytical steady-state model S12
  bayes_s12.R                     MAP-BE and full Bayesian estimation (S12)
  published_models.R              MAP-BE with the three published models
  hybrid.R, ml.R                  hybrid residual correction and pure ML
analysis/
  development/01-08               derivation of the frozen artefacts (development data only)
  03-13                           main evaluation (produces the published results)
  legacy/14                       earlier sampler and 15 frozen LSS (superseded; sensitivity)
  99_compare_with_frozen.R        cell-by-cell comparison with previously saved results
  supplementary/                  Figure 2, Table S2, Figures S1-S5 and Tables S1-S7 (Excel)
models/S12/Sup_db20_mono.txt      Monolix structural model of S12
tests/                            synthetic data generator and test configuration
docs/traceability.md              where each result of the article is produced
```

## 5. What is reproduced, and from what

| Step | Script | Uses | Default |
|---|---|---|---|
| Development dataset (v2 → v4) | `development/01` | `pre_work_train.csv` | run, compared with the frozen v4 |
| S12 estimation (Monolix) | `development/02` | v4 dataset | off (needs Monolix) |
| Schedule screening (36 candidates) | `development/06` | development set | off (long) |
| ML simulations, algorithm choice, 15 LSS | `development/07` | simulated data only | off (long) |
| Hybrid GO/NO-GO rule, alpha | `development/08` | development set | off (long) |
| Cohorts, Table 1, flowchart | `03` | partitions, merged file | run |
| Table 2, pcVPC, NPDE | `04` | frozen S12 parameters | run |
| Reference error (truncation, simulation) | `05` | development set, S12 | run |
| MAP-BE, full Bayesian, published models | `09` | held-out and development sets | run |
| Hybrid final models | `10` | outputs of 09 | run |
| Pure ML, ablations, MLR, classifiers | `11` | simulations + frozen LSS / hyperparameters | run |
| Tables 3–4, dose simulation, subgroups, Figures 3–4 | `12` | outputs of 09–11 | run |
| Integrity checks (R-03 to R-07) | `13` | outputs of 03–12 | run |

With `USE_FROZEN_ARTEFACTS = TRUE` (default), the main evaluation uses the artefacts frozen during
development (v4 dataset, S12 parameters, frozen LSS and hyperparameters), which reproduces the published
numbers. The development scripts can be re-run to show how these artefacts were derived; their outputs are
compared with the frozen artefacts.

## 6. Known deviations and points to be aware of

1. **Data split.** The 80/20 patient-level split and the pre-split exclusion of flat profiles (all
   concentrations < 3 mg/L) were performed upstream; the pipeline starts from the resulting partition files
   and checks that no patient is shared (`03`) and documents the exclusion (`03`, `13`, R-03).
2. **Periodic tail.** S12 was estimated in Monolix with a structural model that sums two previous doses
   explicitly and approximates the rest (`models/S12/Sup_db20_mono.txt`). The evaluation engine
   (`R/s12_engine.R`) sums five previous doses exactly. Development scripts 06–08 and the legacy script use
   the approximate engine, as in the original notebooks.
3. **Table 1.** The development file used by the models (`pre_work_train_v4_mono.csv`) contains only coded
   covariates; demographic characteristics are therefore computed from the raw partition files
   (`Table1_Complete_Demographics.csv`).
4. **Sex coding.** Raw data: `X_SEX` 0 = male, 1 = female. Model covariate `SEX_0 = "1_Sex0"` = male;
   patients of unknown sex are assigned to the reference category with women.
5. **Random seeds.** All random steps of the main evaluation are seeded (master seed 2026). In the original
   ML development notebook (step 3), XGBoost cross-validation ran in parallel workers without seed; the
   ported script now seeds the workers, so re-derived XGBoost hyperparameters may differ marginally from the
   frozen ones. The main evaluation uses the frozen hyperparameters.
6. **Simulations.** The original notebook regenerated the 6,000 simulated profiles whenever `mrgsolve` was
   installed; set `REGENERATE_SIMULATIONS` accordingly (default TRUE).
7. **Superseded code.** The first revision notebook (`Rep_reviewers_pre_CPT.Rmd`) was superseded by the
   final pipeline and is not included. The exploratory model-building history that led to S12 (structural
   and covariate model selection) is described in the Supplementary Material and is available on request.

## 7. Citation and licence

Please cite the article (see `CITATION.cff`). Code released under the MIT licence (`LICENSE`).
