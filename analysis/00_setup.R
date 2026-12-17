# =============================================================================
# 00_setup.R - common set-up, sourced at the top of every analysis script
# -----------------------------------------------------------------------------
# Loads the configuration, the packages and the function library, then creates
# (or re-uses) the run folder. Safe to source several times in one session.
# =============================================================================

if (!file.exists("config/config.R")) {
  stop("config/config.R not found. Copy config/config_template.R to config/config.R and edit the paths.",
       call. = FALSE)
}
source("config/config.R", local = FALSE)

# --- Packages ------------------------------------------------------------------
REQUIRED_PKGS <- c("tidyverse", "parallel", "kernlab", "xgboost", "glmnet", "patchwork")
OPTIONAL_PKGS <- c(mrgsolve = "REGENERATE_SIMULATIONS / RUN_DEV_ML",
                   tidymodels = "RUN_DEV_ML (algorithm comparison)",
                   doParallel = "RUN_DEV_ML (algorithm comparison)",
                   ranger = "RUN_DEV_ML", earth = "RUN_DEV_ML",
                   lixoftConnectors = "RUN_DEV_MONOLIX_S12",
                   conflicted = "namespace conflicts")
miss_pkgs <- REQUIRED_PKGS[!vapply(REQUIRED_PKGS, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs) > 0) stop("Missing required packages: ", paste(miss_pkgs, collapse = ", "), call. = FALSE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(parallel)
  library(kernlab)
  library(xgboost)
  library(glmnet)
  library(patchwork)
})

if (requireNamespace("conflicted", quietly = TRUE)) {
  conflicted::conflicts_prefer(
    stringr::fixed, dplyr::filter, dplyr::select, dplyr::slice,
    stats::predict, stats::coef, dplyr::lag, .quiet = TRUE
  )
}

# --- Function library -------------------------------------------------------------
for (.lib_file in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(.lib_file, local = FALSE)
rm(.lib_file)

# --- Display: no on-screen graphics, no progress bars ---------------------------------
# (figures are written to files with ggsave; on-screen rendering is never needed and
#  could block the RStudio session)
options(device = function(...) grDevices::pdf(file = NULL),
        readr.show_progress = FALSE, readr.show_col_types = FALSE)

# --- Run folder (created once per R session) --------------------------------------
if (!exists("RUN_DIR", envir = .GlobalEnv)) {
  check_out_root(OUT_ROOT, c(DIR_RAW_DATA, DIR_WORK, DIR_FROZEN_RESULTS, dirname(F_TRAIN_V4), DIR_S12))
  # A script launched by run_all.R receives the run folder through MIPD_RUN_DIR
  .run_dir_from_parent <- Sys.getenv("MIPD_RUN_DIR")
  RUN_DIR <- create_run_dir(OUT_ROOT, if (nzchar(.run_dir_from_parent)) .run_dir_from_parent else RESUME_RUN_DIR)
  DIR_TABLES  <- file.path(RUN_DIR, "tables")
  DIR_FIGURES <- file.path(RUN_DIR, "figures")
  DIR_AUDIT   <- file.path(RUN_DIR, "audit_predictions")
  DIR_SIM_OUT <- file.path(RUN_DIR, "simulations")
  DIR_DEV     <- file.path(RUN_DIR, "development")
  DIR_LEGACY  <- file.path(RUN_DIR, "legacy")
  for (d in c(DIR_TABLES, DIR_FIGURES, DIR_AUDIT, DIR_SIM_OUT, DIR_DEV, DIR_LEGACY,
              file.path(RUN_DIR, c("objects", "logs")))) {
    dir.create(d, showWarnings = FALSE, recursive = TRUE)
  }
  f_cfg <- file.path(RUN_DIR, "config_used.R")
  if (!file.exists(f_cfg)) file.copy("config/config.R", f_cfg)
  if (!is_child()) message("Run folder: ", RUN_DIR)
}

if (is.null(N_CORES)) {
  N_CORES <- max(1L, min(parallel::detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
  if (!is.finite(N_CORES) || N_CORES < 1L) N_CORES <- 2L
}

# --- Required inputs for the main evaluation --------------------------------------
check_inputs_main <- function() {
  req <- c(F_TRAIN_V4 = F_TRAIN_V4, F_TEST_RICH = F_TEST_RICH, F_S12_POP = F_S12_POP)
  miss <- req[!file.exists(req)]
  if (length(miss) > 0) stop("Missing input file(s): ", paste(names(miss), miss, sep = " = ", collapse = "; "), call. = FALSE)
  invisible(TRUE)
}

theme_pub <- ggplot2::theme_classic(base_size = 11) +
  ggplot2::theme(panel.background = ggplot2::element_rect(fill = "white", color = NA),
                 plot.background  = ggplot2::element_rect(fill = "white", color = NA),
                 strip.background = ggplot2::element_rect(fill = "grey96", color = "grey40"))
