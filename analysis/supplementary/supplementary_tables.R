# =============================================================================
# supplementary_tables.R - assemble Supplementary Tables S1-S7 of the manuscript
# -----------------------------------------------------------------------------
# Reads the CSV tables of an existing run folder and writes, in
# <run>/supplementary/:
#   - Supplementary_Tables_S1-S7.xlsx : one workbook, one sheet per table part,
#                                       plus a README sheet with the titles
#   - Supplementary_Table_S1.xlsx ... Supplementary_Table_S7.xlsx : one workbook per table
# Method labels are renamed (S12 -> PSS-2G), French column names are translated,
# and Table S7c keeps the test-set rows only. Nothing is recomputed and no file
# is overwritten.
# Run supplementary_items.R first (it builds the Table S2 parts).
# Usage: set the working directory to the repository root (or give RUN_DIR), then source this file.
# =============================================================================
RUN_DIR <- NULL   # NULL = most recent outputs/run_* folder of this repository; or the full path of a run folder
if (is.null(RUN_DIR)) {
  runs <- sort(list.dirs("outputs", recursive = FALSE, full.names = TRUE))
  runs <- runs[grepl("^run_", basename(runs))]
  if (!length(runs)) stop("No run folder found in ", normalizePath("outputs", mustWork = FALSE),
                          ".
Set the working directory to the repository root (setwd) or give RUN_DIR explicitly.", call. = FALSE)
  RUN_DIR <- tail(runs, 1)
}
message("Run folder used: ", normalizePath(RUN_DIR, winslash = "/"))
# Where the original notebooks saved their outputs: searched when a file is not in the run folder
# (e.g. the earlier-sampler results, produced by the run only if RUN_LEGACY_EARLIER_SAMPLER = TRUE)
SEARCH_ROOTS <- NULL   # NULL = DIR_WORK of config/config.R (folder of the original notebooks), if defined
if (is.null(SEARCH_ROOTS)) {
  SEARCH_ROOTS <- character(0)
  if (file.exists("config/config.R")) {
    cfg_tmp <- new.env(); try(sys.source("config/config.R", envir = cfg_tmp), silent = TRUE)
    if (exists("DIR_WORK", envir = cfg_tmp)) SEARCH_ROOTS <- get("DIR_WORK", envir = cfg_tmp)
  }
}

if (!dir.exists(file.path(RUN_DIR, "tables")))
  stop("Run folder not found: ", RUN_DIR, "\nCheck RUN_DIR at the top of this script.", call. = FALSE)
if (!requireNamespace("writexl", quietly = TRUE))
  stop("Package 'writexl' is needed: install.packages(\"writexl\")", call. = FALSE)

TAB <- file.path(RUN_DIR, "tables")
SUP <- file.path(RUN_DIR, "supplementary")
dir.create(SUP, showWarnings = FALSE)

new_path <- function(file) {                      # never overwrite: add _attemptN
  if (!file.exists(file)) return(file)
  ext <- tools::file_ext(file); stem <- sub(paste0("\\.", ext, "$"), "", file); k <- 2
  while (file.exists(sprintf("%s_attempt%d.%s", stem, k, ext))) k <- k + 1
  sprintf("%s_attempt%d.%s", stem, k, ext)
}
latest <- function(dir, pattern) {                # latest attempt of a file
  f <- list.files(dir, pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (!length(f)) return(NA_character_)
  f[which.max(file.mtime(f))]
}

# ---- Harmonization of labels ----------------------------------------------------
col_tr <- c(Famille = "Family", Schema = "Schedule", Methode = "Method", Algorithme = "Algorithm",
            Grille = "Grid", Regime = "Regime", Troncature = "Truncation", Modalite = "Modality",
            Strate = "Stratum", Decision = "Decision")
val_tr <- c("1_IPRED_bruit10" = "Simulated (individual predictions + 10% noise)",
            "2_IPRED_pur_0pct" = "Simulated (individual predictions, no noise)",
            "3_Vraies_DV" = "Observed concentrations",
            "A_0-6h_T0" = "With predose sample, ending at 4-6 h",
            "B_0-6h_noT0" = "Without predose sample, ending at 6 h",
            "C_avec_8h" = "With predose sample, ending at 8 h",
            "1_AUC_0-12h_logdown" = "AUC0-12h, log-down reference",
            "1_CV10_Train75" = "10-fold CV, 75% training set",
            "2_TestSim_25" = "25% simulated hold-out",
            "1_MAP_BE_S12" = "MAP-BE (PSS-2G)", "2_FullBayes_S12" = "Full Bayesian (PSS-2G)",
            "3_FB_LOESS_Baklouti" = "FB + LOESS de-shrinking",
            "4_Hybride_Destere_glmnet" = "Hybrid, glmnet", "5_Hybride_Destere_XGB" = "Hybrid, XGBoost",
            "Profils complets tronques a 8h + fermeture C0" = "Complete profiles truncated at 8 h + C0 closure",
            "Profils complets tronques a 6h + fermeture C0" = "Complete profiles truncated at 6 h + C0 closure")
lab_method <- function(m) {
  out <- m
  out[grepl("FullBayes_S12_Median|FB_S12_Median", m)] <- "Full Bayesian (PSS-2G), posterior median"
  out[grepl("FullBayes_S12_Mean|FB_S12_Mean", m)]     <- "Full Bayesian (PSS-2G), posterior mean"
  out[grepl("^0?3_MAP_BE_S12$|^3_MAP_BE_S12$", m)]     <- "MAP-BE (PSS-2G)"
  out[grepl("MAP_BE_Chen", m)]                         <- "MAP-BE (Chen et al.)"
  out[grepl("MAP_BE_Winter", m)]                       <- "MAP-BE (de Winter et al.)"
  out[grepl("MAP_BE_Fromage", m)]                      <- "MAP-BE (Fromage et al.)"
  out[grepl("lamMin", m)]                              <- "Hybrid (pre-specified lambda)"
  out[grepl("lam1se", m)]                              <- "Hybrid (post hoc lambda)"
  out[grepl("MLR", m)]                                 <- "Multiple linear regression"
  out[grepl("Sim10_SVM", m)]                           <- "Pure ML, SVM (10% noise)"
  out[grepl("Sim10_XGB", m)]                           <- "Pure ML, XGBoost (10% noise)"
  out[grepl("Sim40_SVM", m)]                           <- "Pure ML, SVM (40.6% noise)"
  out[grepl("Sim40_XGB", m)]                           <- "Pure ML, XGBoost (40.6% noise)"
  out[grepl("S12_40_XGB", m)]                          <- "ML trained on PSS-2G simulations only (XGBoost)"
  out[grepl("LOGO_NoS12|NoS12", m)]                    <- "ML trained without PSS-2G (XGBoost)"
  out[grepl("Real.*SVM", m)]                           <- "ML trained on real data (SVM)"
  out[grepl("Real.*XGB", m)]                           <- "ML trained on real data (XGBoost)"
  out
}
tidy <- function(d) {
  names(d) <- ifelse(names(d) %in% names(col_tr), col_tr[names(d)], names(d))
  for (j in seq_along(d)) if (is.character(d[[j]])) {
    x <- d[[j]]
    x <- ifelse(x %in% names(val_tr), val_tr[x], x)
    if (names(d)[j] %in% c("Method", "Methods")) x <- lab_method(x)
    x <- gsub("S12", "PSS-2G", x, fixed = TRUE)
    d[[j]] <- x
  }
  d
}
rd <- function(f) tidy(read.csv(f, check.names = FALSE, stringsAsFactors = FALSE))

# ---- Content of each supplementary table ---------------------------------------
spec <- list(
  S1 = list(title = "Table S1. Eligibility flowchart (TRIPOD+AI).",
            parts = list(S1_eligibility = c(TAB, "^TableS1_TRIPOD_Eligibility_Flowchart"))),
  S2 = list(title = "Table S2. Development-phase results: (a) screening of 36 four-sample schedules on simulated concentrations; (b) refinement of the best schedules on observed concentrations; (c) hybrid selection rule; (d) comparison of five ML algorithms on simulated data; (e) permutation importance of sampling times.",
            parts = list(S2a_schedule_screening   = c(SUP, "^TableS2_S2a_schedule_screening"),
                         S2b_schedule_refinement  = c(SUP, "^TableS2_S2b_schedule_refinement"),
                         S2c_hybrid_selection     = c(SUP, "^TableS2_S2c_hybrid_selection_rule"),
                         S2d_ML_algorithms        = c(SUP, "^TableS2_S2d_ML_algorithm_comparison"),
                         S2e_time_importance      = c(SUP, "^TableS2_S2e_sampling_time_importance"))),
  S3 = list(title = "Table S3. Full Bayesian estimation: (a) sampler diagnostics; (b) stability across three random seeds; (c) CL/F shrinkage, FB vs. MAP-BE; (d) observed AUC0-8h, FB vs. MAP-BE; (e) exact vs. nominal sampling times; (f) comparison with full-profile FB; (g) results with the earlier sampler.",
            parts = list(S3a_sampler_diagnostics = c(TAB, "^TableS4_FullBayes_ESS_MCMC_Rhat"),
                         S3b_seed_stability      = c(TAB, "^TableS4b_FullBayes_3Seed_Stability"),
                         S3c_CL_shrinkage        = c(TAB, "^TableS5_CL_Shrinkage_by_Schedule"),
                         S3d_observed_AUC0_8h    = c(TAB, "^TableS6_Observed_AUC08_FB_vs_MAP"),
                         S3e_exact_vs_nominal    = c(TAB, "^TableS7_Exact_vs_Nominal_Timing"),
                         S3f_vs_full_profile_FB  = c(TAB, "^TableS16_Paired_Bootstrap_and_TOST"),
                         S3g_earlier_sampler     = c(file.path(RUN_DIR, "legacy"), "^S4B_Table5_Benchmark_Ref_5pts_and_0246h"))),
  S4 = list(title = "Table S4. Hybrid approach: (a) corrections and clipping; (b) deployable coefficients; (c) bootstrap stability of the selected predictors.",
            parts = list(S4a_corrections  = c(TAB, "^TableS8_Hybrid_Corrections_and_Clipping"),
                         S4b_coefficients = c(TAB, "^TableS9_Hybrid_Deployable_Coefficients_TRIPOD"),
                         S4c_stability    = c(TAB, "^TableS10_Hybrid_Bootstrap_Stability_Top15"))),
  S5 = list(title = "Table S5. Pure ML: (a) underexposure classifiers (discrimination and calibration); (b) training variability over 10 repetitions.",
            parts = list(S5a_classifiers          = c(TAB, "^TableS11_Binary_ML_Classifiers_Discrimination_Calibration"),
                         S5b_training_variability = c(TAB, "^TableS12_ML_10Rep_Training_Variability"))),
  S6 = list(title = "Table S6. Simulated 180-mg dose decisions and credible-interval coverage.",
            parts = list(S6_dose_decisions = c(TAB, "^TableS17_Empirical_180mg_Dosing_Simulation"))),
  S7 = list(title = "Table S7. Results under alternative references: (a) exponential tail without C0 closure; (b) linear trapezoidal rule; (c) test occasions sampled beyond 9 h.",
            parts = list(S7a_reference_no_C0   = c(TAB, "^TableS13_Master_Comparison_NoC0_ExpTail"),
                         S7b_reference_linear  = c(TAB, "^TableS13b_Master_Comparison_Linear_Trapezoidal"),
                         S7c_profiles_gt9h     = c(TAB, "^TableS15_Complete_Profiles_gt9h_Pooled_and_Split")))
)

# ---- Assembly ---------------------------------------------------------------------
all_sheets <- list(); readme <- list(); missing <- character(0)
for (tb in names(spec)) {
  sheets <- list()
  for (pn in names(spec[[tb]]$parts)) {
    loc <- spec[[tb]]$parts[[pn]]
    f <- latest(loc[1], paste0(loc[2], ".*\\.csv$"))
    for (root in SEARCH_ROOTS) {                                     # fall back on the original folders
      if (!is.na(f) || !dir.exists(root)) next
      f <- latest(root, paste0(loc[2], ".*\\.csv$"))
    }
    if (is.na(f)) { missing <- c(missing, sprintf("%s (%s)", pn, loc[2])); next }
    d <- rd(f)
    if (pn == "S7c_profiles_gt9h" && "Subset" %in% names(d)) {      # test set only
      d <- d[d$Subset == "3_HoldOut_gt9h", setdiff(names(d), "Subset"), drop = FALSE]
    }
    sheets[[pn]] <- d
    readme[[length(readme) + 1]] <- data.frame(Table = paste("Table", tb), Sheet = pn,
                                               Title = spec[[tb]]$title,
                                               Source = if (startsWith(normalizePath(f, winslash = "/"), normalizePath(RUN_DIR, winslash = "/"))) basename(f) else f)
  }
  if (length(sheets)) {
    writexl::write_xlsx(c(list(Title = data.frame(Title = spec[[tb]]$title)), sheets),
                        new_path(file.path(SUP, sprintf("Supplementary_Table_%s.xlsx", tb))))
    all_sheets <- c(all_sheets, sheets)
  }
}
readme <- do.call(rbind, readme)
f_all <- new_path(file.path(SUP, "Supplementary_Tables_S1-S7.xlsx"))
writexl::write_xlsx(c(list(README = readme), all_sheets), f_all)

print(readme[, c("Table", "Sheet", "Source")], row.names = FALSE)
if (length(missing)) message("\nNot found (sheet skipped):\n  ", paste(missing, collapse = "\n  "))
message("\nCombined workbook: ", f_all,
        "\nOne workbook per table: ", file.path(SUP, "Supplementary_Table_S1.xlsx ... S7.xlsx"))
