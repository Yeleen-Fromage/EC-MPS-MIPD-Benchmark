# =============================================================================
# run_all.R - runs the whole pipeline
# -----------------------------------------------------------------------------
# Usage, from the repository root (RStudio: Session > Set Working Directory):
#   source("run_all.R")
# or from a terminal:
#   Rscript run_all.R
#
# Each analysis script runs in its OWN, fresh R process (Rscript). This makes the
# run independent of the RStudio console and of anything left in the session,
# and every script starts from the same state whatever happened before.
# The console shows one line per script; the full output of each script is
# written to outputs/run_<date>_<time>/logs/<script>.log.
#
# Every output goes to a new folder outputs/run_<date>_<time>/ (see config/config.R).
# Existing files are never overwritten. Approximate duration with 4 cores: 3-5 h.
# To complete an interrupted run, set RESUME_RUN_DIR in config/config.R: scripts
# already completed in that folder are skipped.
# =============================================================================
local({
  scripts <- c(
    # Development steps (switches in config/config.R)
    "analysis/development/01_dev_data_preparation.R",
    "analysis/development/02_dev_s12_estimation_monolix.R",
    "analysis/development/06_dev_schedule_screening.R",
    "analysis/development/07_dev_ml_simulation_selection.R",
    "analysis/development/08_dev_hybrid_selection.R",
    # Main evaluation (produces the published results)
    "analysis/03_cohorts_and_table1.R",
    "analysis/04_s12_parameters_and_qualification.R",
    "analysis/05_reference_uncertainty.R",
    "analysis/09_bayesian_estimation.R",
    "analysis/10_hybrid_final.R",
    "analysis/11_pure_ml_final.R",
    "analysis/12_comparisons_tables_figures.R",
    "analysis/13_audit_checks.R",
    # Superseded analyses kept as sensitivity (switch RUN_LEGACY_EARLIER_SAMPLER)
    "analysis/legacy/14_legacy_earlier_sampler_15LSS.R",
    # Comparison with previously saved results (read-only)
    "analysis/99_compare_with_frozen.R"
  )
  if (!file.exists("run_all.R")) stop("Set the working directory to the repository folder (the one containing run_all.R).")

  # Creates a new run folder (or re-uses RESUME_RUN_DIR) and checks the configuration
  old <- intersect(c("RUN_DIR", "DIR_TABLES", "DIR_FIGURES", "DIR_AUDIT", "DIR_SIM_OUT", "DIR_DEV", "DIR_LEGACY"),
                   ls(envir = .GlobalEnv))
  if (length(old)) rm(list = old, envir = .GlobalEnv)
  Sys.unsetenv(c("MIPD_RUN_DIR", "MIPD_CHILD"))
  source("analysis/00_setup.R")
  run_dir <- get("RUN_DIR", envir = .GlobalEnv)
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

  t0 <- Sys.time()
  for (s in scripts) {
    nm <- basename(s)
    done <- file.path(run_dir, "logs", paste0(nm, ".done"))
    if (file.exists(done)) { message(sprintf("[%s] %-52s already completed: skipped", format(Sys.time(), "%H:%M"), nm)); next }

    log_f <- file.path(run_dir, "logs", sub("\\.R$", ".log", nm)); k <- 1L
    while (file.exists(log_f)) { k <- k + 1L; log_f <- file.path(run_dir, "logs", sub("\\.R$", paste0("_attempt", k, ".log"), nm)) }
    message(sprintf("[%s] %-52s running... (log: logs/%s)", format(Sys.time(), "%H:%M"), nm, basename(log_f)))
    t1 <- Sys.time()
    # the child process inherits these two variables (system2(env = ) is not supported on Windows)
    Sys.setenv(MIPD_RUN_DIR = run_dir, MIPD_CHILD = "1")
    status <- system2(rscript, args = c("--no-save", "--no-restore", shQuote(s)),
                      stdout = log_f, stderr = log_f, wait = TRUE)
    Sys.unsetenv(c("MIPD_RUN_DIR", "MIPD_CHILD"))
    mins <- as.numeric(difftime(Sys.time(), t1, units = "mins"))
    if (!identical(as.integer(status), 0L)) {
      tail_log <- if (file.exists(log_f)) tail(readLines(log_f, warn = FALSE), 25) else "(no log)"
      message("\n---- last lines of ", basename(log_f), " ----\n", paste(tail_log, collapse = "\n"))
      stop(sprintf("Pipeline stopped at %s (%.1f min). See %s. After fixing the problem, set RESUME_RUN_DIR in config/config.R to\n  \"%s\"\nand run source(\"run_all.R\") again: completed scripts will be skipped.",
                   nm, mins, log_f, run_dir), call. = FALSE)
    }
    file.create(done)
    message(sprintf("[%s] %-52s done in %.1f min", format(Sys.time(), "%H:%M"), nm, mins))
  }

  f_si <- file.path(run_dir, "sessionInfo.txt")
  if (!file.exists(f_si)) {
    system2(rscript, args = c("-e", shQuote(paste0(
      "suppressPackageStartupMessages(for (p in c('tidyverse','kernlab','xgboost','glmnet','patchwork','mrgsolve')) ",
      "if (requireNamespace(p, quietly = TRUE)) library(p, character.only = TRUE)); print(sessionInfo())"))),
      stdout = f_si, stderr = f_si)
  }
  f_cmp <- sort(list.files(run_dir, pattern = "^comparison_with_frozen.*\\.csv$", full.names = TRUE), decreasing = TRUE)[1]
  if (!is.na(f_cmp)) {
    cmp <- utils::read.csv(f_cmp, stringsAsFactors = FALSE)
    message(sprintf("\nComparison with previously saved results: %d tables identical, %d different, %d not comparable.",
                    sum(cmp$Status == "IDENTICAL"), sum(cmp$Status == "DIFFERENT"),
                    sum(!cmp$Status %in% c("IDENTICAL", "DIFFERENT"))))
  }
  message(sprintf("\nPipeline completed in %.1f min. Outputs: %s",
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), run_dir))
})
