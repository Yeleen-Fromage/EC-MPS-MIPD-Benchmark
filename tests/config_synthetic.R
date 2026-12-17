# Configuration for the SYNTHETIC smoke test (copy to config/config.R).
DIR_RAW_DATA <- "tests/synthetic_data"
DIR_WORK     <- "tests/synthetic_data"
F_TRAIN_RAW  <- file.path(DIR_RAW_DATA, "pre_work_train.csv")
F_TEST_RICH  <- file.path(DIR_RAW_DATA, "pre_work_test_n_sup_6.csv")
F_TEST_ALL   <- file.path(DIR_RAW_DATA, "pre_work_test.csv")
F_MERGED_RAW <- file.path(DIR_RAW_DATA, "Myfortic_merged_synthetic.csv")
F_TRAIN_V4       <- file.path(DIR_WORK, "pre_work_train_v4_mono.csv")
DIR_S12          <- file.path(DIR_WORK, "S12_omB060_monoErr")
F_S12_POP        <- file.path(DIR_S12, "populationParameters.txt")
F_S12_FIM        <- file.path(DIR_S12, "fim_lin_resume.csv")
F_FROZEN_LSS_RDS <- file.path(DIR_WORK, "S3_frozen_LSS_objects.rds")
F_SIM_CLEAN_CACHE <- file.path(DIR_WORK, "simulations", "S1_sim_exact_noiseless.rds")
F_SIM_NOISY_CACHE <- file.path(DIR_WORK, "simulations", "S1_sim_exact_noisy10_LOQ.rds")
DIR_FROZEN_RESULTS <- file.path(DIR_WORK, "previous_results")
OUT_ROOT <- "outputs_synthetic"
RESUME_RUN_DIR <- NULL
RUN_DEV_DATA_PREPARATION <- TRUE
RUN_DEV_MONOLIX_S12      <- FALSE
RUN_DEV_SCHEDULES        <- FALSE
RUN_DEV_ML               <- FALSE
RUN_DEV_HYBRID           <- FALSE
RUN_LEGACY_EARLIER_SAMPLER <- FALSE
USE_FROZEN_ARTEFACTS   <- TRUE
REGENERATE_SIMULATIONS <- FALSE
RUN_ML_10_REPETITIONS  <- TRUE
MASTER_SEED      <- 2026L
N_BOOT           <- 200L
SIGMA_LOG_WINTER <- 0.40
N_CORES          <- 2L
