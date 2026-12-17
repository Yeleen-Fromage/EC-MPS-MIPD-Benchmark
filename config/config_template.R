# =============================================================================
# CONFIGURATION TEMPLATE
# -----------------------------------------------------------------------------
# 1. Copy this file to config/config.R (config.R is git-ignored).
# 2. Edit the paths below so that they point to YOUR local copies of the data.
# 3. Never point OUT_ROOT to a folder that already contains results you want to
#    keep: the pipeline refuses to start if OUT_ROOT is inside an input folder.
#
# All INPUT files are opened read-only. The pipeline writes ONLY inside a new,
# time-stamped run folder created under OUT_ROOT, and never overwrites a file.
# =============================================================================

# -----------------------------------------------------------------------------
# A. Input data (pseudonymised patient data - NOT distributed with the code)
# -----------------------------------------------------------------------------
DIR_RAW_DATA <- "path/to/raw_data"          # folder with the raw pharmacokinetic files
DIR_WORK     <- "path/to/work_folder"       # folder with the frozen development artefacts

# Development partition (80%, all occasions), as produced by the 80/20 patient-level split
F_TRAIN_RAW  <- file.path(DIR_RAW_DATA, "pre_work_train.csv")
# Held-out partition (20%): rich occasions (>= 6 samples) and, optionally, all occasions
F_TEST_RICH  <- file.path(DIR_RAW_DATA, "pre_work_test_n_sup_6.csv")
F_TEST_ALL   <- file.path(DIR_RAW_DATA, "pre_work_test.csv")            # optional (Table 1 completeness)
# Merged database before eligibility filtering and split (flowchart, hub and assay mapping)
F_MERGED_RAW <- file.path(DIR_RAW_DATA, "Myfortic_merged_30_10_2026_Limoges_2_Lyon_V2.csv")

# -----------------------------------------------------------------------------
# B. Frozen artefacts used to reproduce the published results
#    (produced by the development scripts; kept frozen for the evaluation)
# -----------------------------------------------------------------------------
F_TRAIN_V4       <- file.path(DIR_WORK, "pre_work_train_v4_mono.csv")
DIR_S12          <- file.path(DIR_WORK, "S12_omB060_monoErr")
F_S12_POP        <- file.path(DIR_S12, "populationParameters.txt")
F_S12_FIM        <- file.path(DIR_S12, "fim_lin_resume.csv")             # optional (SE / RSE for Table 2)
# DIR_S12 must also contain IndividualParameters/estimatedIndividualParameters.txt
# (Monolix output; used only by the development schedule screening, script 06)
F_FROZEN_LSS_RDS <- file.path(DIR_WORK, "ML_full_Sayadi_workflow", "step3_LSS_optimisation",
                              "S3_frozen_LSS_objects.rds")
# Only used when REGENERATE_SIMULATIONS = FALSE
F_SIM_CLEAN_CACHE <- file.path(DIR_WORK, "FINAL_GITHUB_PUBLICATION_OUTPUTS", "simulations", "S1_sim_exact_noiseless.rds")
F_SIM_NOISY_CACHE <- file.path(DIR_WORK, "FINAL_GITHUB_PUBLICATION_OUTPUTS", "simulations", "S1_sim_exact_noisy10_LOQ.rds")

# -----------------------------------------------------------------------------
# C. Previously saved results (read-only), used by analysis/99_compare_with_frozen.R
# -----------------------------------------------------------------------------
DIR_FROZEN_RESULTS <- file.path(DIR_WORK, "FINAL_GITHUB_PUBLICATION_OUTPUTS")

# -----------------------------------------------------------------------------
# D. Output root: a NEW sub-folder "run_<date>_<time>" is created here at each run
# -----------------------------------------------------------------------------
OUT_ROOT <- file.path(getwd(), "outputs")
# To complete an interrupted run, give the existing run folder here (files already
# present are never overwritten; scripts that would rewrite them stop with an error).
RESUME_RUN_DIR <- NULL

# -----------------------------------------------------------------------------
# E. Execution switches
# -----------------------------------------------------------------------------
# Development steps (re-derive the frozen artefacts). They do NOT feed the main
# evaluation when USE_FROZEN_ARTEFACTS = TRUE; their outputs are compared with
# the frozen artefacts instead.
RUN_DEV_DATA_PREPARATION <- TRUE    # pre_work_train.csv -> v2 -> v3 -> v4_mono (seconds)
RUN_DEV_MONOLIX_S12      <- FALSE   # requires Monolix + lixoftConnectors (~5 min)
RUN_DEV_SCHEDULES        <- FALSE   # screening of 36 candidate 4-sample schedules (~1-2 h)
RUN_DEV_ML               <- FALSE   # ML steps 1-3: simulations, algorithm choice, LSS freezing (~2-4 h)
RUN_DEV_HYBRID           <- FALSE   # hybrid GO/NO-GO rule and alpha selection, training set only (~1 h)
RUN_LEGACY_EARLIER_SAMPLER <- FALSE # earlier sampler (3,000 draws) and 15 frozen LSS (~1-2 h)

# Main evaluation
USE_FROZEN_ARTEFACTS   <- TRUE      # TRUE = reproduce the published numbers exactly
REGENERATE_SIMULATIONS <- TRUE      # TRUE = regenerate the 6,000 simulated profiles (needs mrgsolve)
RUN_ML_10_REPETITIONS  <- TRUE

# -----------------------------------------------------------------------------
# F. Fixed analysis constants (do not change to reproduce the published results)
# -----------------------------------------------------------------------------
MASTER_SEED      <- 2026L
N_BOOT           <- 2000L
SIGMA_LOG_WINTER <- 0.40   # residual log-normal SD assumed for de Winter et al. (2008) MAP-BE
N_CORES          <- NULL   # NULL = automatic (physical cores - 1, max 4)
