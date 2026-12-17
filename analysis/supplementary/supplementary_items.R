# =============================================================================
# supplementary_items.R - Supplementary Table S2 and Supplementary Figures S1-S5
# -----------------------------------------------------------------------------
# Builds the supplementary items of the manuscript from the tables of an
# existing run folder. Nothing is recomputed except plots and table layouts;
# no existing file is overwritten (a new "_attemptN" file is written instead).
#
#   Table S2   Development-phase results (schedule screening, hybrid selection
#              rule, ML algorithm comparison, importance of sampling times)
#   Figure S1  Error of the noncompartmental reference (replaces Tables S3/S3a)
#   Figure S2  Qualification of the PSS-2G model (existing pcVPC/NPDE figure)
#   Figure S3  Agreement and relative Bland-Altman plots, 0-2-4-6-8 h
#   Figure S4  Primary reference vs truly complete profiles (> 9 h), test set only
#   Figure S5  Subgroup analyses (replaces Table S18)
#
# Usage: set the working directory to the repository root (or give RUN_DIR and
# SEARCH_ROOTS explicitly), then source this file.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

REPO_DIR <- getwd()   # repository root (needed only to re-run development scripts)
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
# Folders where the original notebooks saved their development outputs (searched recursively)
SEARCH_ROOTS <- NULL   # NULL = DIR_WORK of config/config.R (folder of the original notebooks), if defined
if (is.null(SEARCH_ROOTS)) {
  SEARCH_ROOTS <- character(0)
  if (file.exists("config/config.R")) {
    cfg_tmp <- new.env(); try(sys.source("config/config.R", envir = cfg_tmp), silent = TRUE)
    if (exists("DIR_WORK", envir = cfg_tmp)) SEARCH_ROOTS <- get("DIR_WORK", envir = cfg_tmp)
  }
}
RUN_MISSING_DEV <- FALSE   # TRUE = run development scripts 06/07/08 if their outputs are not found (1 to 7 h)

if (!dir.exists(file.path(RUN_DIR, "tables")))
  stop("Run folder not found: ", RUN_DIR, "\nCheck REPO_DIR and RUN_DIR at the top of this script ",
       "(RUN_DIR must contain the subfolders tables/, figures/ and audit_predictions/).", call. = FALSE)

OUT_DIR <- file.path(RUN_DIR, "supplementary")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
new_path <- function(file) {                      # never overwrite: add _attemptN
  if (!file.exists(file)) return(file)
  ext <- tools::file_ext(file); stem <- sub(paste0("\\.", ext, "$"), "", file); k <- 2
  while (file.exists(sprintf("%s_attempt%d.%s", stem, k, ext))) k <- k + 1
  sprintf("%s_attempt%d.%s", stem, k, ext)
}
save_csv <- function(d, name) { f <- new_path(file.path(OUT_DIR, name)); write.csv(d, f, row.names = FALSE); f }
save_fig <- function(p, name, w, h) {
  f1 <- new_path(file.path(OUT_DIR, paste0(name, ".png")))
  f2 <- new_path(file.path(OUT_DIR, paste0(name, ".pdf")))
  ggsave(f1, p, width = w, height = h, dpi = 300, bg = "white")
  if (capabilities("cairo")) ggsave(f2, p, width = w, height = h, bg = "white", device = cairo_pdf)
  else ggsave(f2, p, width = w, height = h, bg = "white")
  f1
}
latest_in <- function(dir, pattern) {             # latest attempt of a run table
  f <- list.files(dir, pattern = pattern, full.names = TRUE, recursive = TRUE)
  if (!length(f)) return(NA_character_)
  f[which.max(file.mtime(f))]
}
find_file <- function(name) {                     # run folder first, then the original folders
  hits <- list.files(file.path(RUN_DIR, "development"), pattern = paste0("^", name, "$"),
                     full.names = TRUE, recursive = TRUE)
  for (root in SEARCH_ROOTS) {
    if (length(hits)) break
    if (dir.exists(root)) hits <- list.files(root, pattern = paste0("^", name, "$"), full.names = TRUE, recursive = TRUE)
  }
  if (!length(hits)) return(NA_character_)
  hits[which.max(file.mtime(hits))]
}
rd <- function(f) read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
lab_method <- function(m) {                       # PSS-2G naming for all figures
  out <- m
  out[grepl("FullBayes_S12_Median|FB_S12_Median", m)] <- "Full Bayesian (PSS-2G)"
  out[grepl("FullBayes_S12_Mean|FB_S12_Mean", m)]     <- "Full Bayesian, posterior mean"
  out[grepl("MAP_BE_S12", m)]                          <- "MAP-BE (PSS-2G)"
  out[grepl("lamMin|Hybrid_Destere_lamMin", m)]        <- "Hybrid (pre-specified)"
  out[grepl("lam1se", m)]                              <- "Hybrid (post hoc lambda)"
  out[grepl("Sim10_SVM", m)]                           <- "Pure ML, SVM"
  out[grepl("Sim10_XGB", m)]                           <- "Pure ML, XGBoost"
  out[grepl("S12_40_XGB", m)]                          <- "ML trained on PSS-2G simulations only"
  out[grepl("Real.*SVM", m)]                           <- "ML trained on real data (SVM)"
  out[grepl("Real.*XGB", m)]                           <- "ML trained on real data (XGBoost)"
  out
}
ci_parse <- function(x) {                         # "15.23 [12.70; 18.40]" -> lo, hi
  m <- regmatches(x, regexec("\\[\\s*(-?[0-9.]+);\\s*(-?[0-9.]+)\\]", x))
  data.frame(lo = as.numeric(sapply(m, `[`, 2)), hi = as.numeric(sapply(m, `[`, 3)))
}
theme_s <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.background = element_rect(fill = "white", colour = NA), legend.position = "top")
tab_dir <- file.path(RUN_DIR, "tables")
index <- list()

# ===========================================================================
# TABLE S2 - development-phase results
# ===========================================================================
dev_files <- c(
  screening   = "01_criblage_36_schemas_IPRED10.csv",          # script 06
  refinement  = "02_raffinage_top_schemas_S12.csv",             # script 06
  algorithms  = "S2_algo_comparison_CV10_and_Test25.csv",       # script 07
  importance  = "S3_Volet1_time_importance_permutation.csv",    # script 07
  hybrid_rule = "02_CV10_train_bootstrap_GO_NOGO.csv",          # script 08
  hybrid_alpha = "04_alpha_selected_on_training.csv")           # script 08 (optional)
dev_script <- c(screening = "06", refinement = "06", algorithms = "07", importance = "07",
                hybrid_rule = "08", hybrid_alpha = "08")
found <- vapply(dev_files, find_file, character(1))

if (any(is.na(found)) && RUN_MISSING_DEV) {
  need <- unique(dev_script[is.na(found)])
  if (!file.exists(file.path(REPO_DIR, "run_all.R"))) stop("Re-running development scripts requires the working directory to be the repository root.", call. = FALSE)
  old_wd <- setwd(REPO_DIR)   # development scripts use paths relative to the repository
  cfg <- new.env(); sys.source("config/config.R", envir = cfg)
  flag <- c("06" = "RUN_DEV_SCHEDULES", "07" = "RUN_DEV_ML", "08" = "RUN_DEV_HYBRID")
  off <- flag[need][!vapply(flag[need], function(v) isTRUE(get0(v, envir = cfg)), logical(1))]
  if (length(off)) { setwd(old_wd); stop("Set ", paste(off, collapse = ", "), " <- TRUE in config/config.R, then source this file again.") }
  scripts <- c("06" = "analysis/development/06_dev_schedule_screening.R",
               "07" = "analysis/development/07_dev_ml_simulation_selection.R",
               "08" = "analysis/development/08_dev_hybrid_selection.R")
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  for (s in scripts[need]) {
    message("Running ", s, " (this can take hours)...")
    Sys.setenv(MIPD_RUN_DIR = normalizePath(RUN_DIR), MIPD_CHILD = "1")
    log_f <- new_path(file.path(RUN_DIR, "logs", paste0(basename(s), "_supplementary.log")))
    st <- system2(rscript, c("--no-save", "--no-restore", shQuote(s)), stdout = log_f, stderr = log_f)
    Sys.unsetenv(c("MIPD_RUN_DIR", "MIPD_CHILD"))
    if (st != 0) { setwd(old_wd); stop(s, " failed; see ", log_f) }
  }
  setwd(old_wd)
  found <- vapply(dev_files, find_file, character(1))
}

if (any(is.na(found[names(found) != "hybrid_alpha"]))) {
  message("\nTable S2: these development outputs were not found:\n  ",
          paste(sprintf("%s (script %s)", dev_files[is.na(found)], dev_script[is.na(found)]), collapse = "\n  "),
          "\nThe found parts are still written. To compute the missing ones, set the matching",
          "\nRUN_DEV_* switches to TRUE in config/config.R and RUN_MISSING_DEV <- TRUE above.")
}

keep_cols <- function(d, cols) d[, intersect(cols, names(d)), drop = FALSE]
s2 <- list()
if (!is.na(found["screening"])) {
  d <- rd(found["screening"])
  d$Family <- c(A_ = "With predose sample, ending at 4-6 h", B_ = "Without predose sample, ending at 6 h",
                C_ = "With predose sample, ending at 8 h")[substr(d$Famille, 1, 2)]
  s2$S2a_schedule_screening <- keep_cols(d, c("Family", "Schema", "n", "rMPE_pct", "rRMSE_pct", "out20_pct",
                                              "rRMSE_Rein", "out20_Rein", "rRMSE_Comp"))
}
if (!is.na(found["refinement"])) {
  d <- rd(found["refinement"])
  if (all(c("Source", "Ref") %in% names(d))) d <- d[d$Ref == "1_AUC_0-12h_logdown", ]
  s2$S2b_schedule_refinement <- keep_cols(d, c("Famille", "Schema", "Source", "n", "rMPE_pct", "rRMSE_pct", "MdAPE_pct", "out20_pct"))
}
if (!is.na(found["hybrid_rule"]))  s2$S2c_hybrid_selection_rule <- rd(found["hybrid_rule"])
if (!is.na(found["algorithms"])) {
  d <- rd(found["algorithms"])
  s2$S2d_ML_algorithm_comparison <- keep_cols(d, c("Scenario", "Regime", "Grille", "Evaluation", "Algorithme",
                                                   "n_valid", "rMPE_pct", "rRMSE_pct", "MdAPE_pct", "out20_pct"))
}
if (!is.na(found["importance"])) s2$S2e_sampling_time_importance <- rd(found["importance"])
if (!is.na(found["hybrid_alpha"])) s2$S2f_hybrid_alpha <- rd(found["hybrid_alpha"])   # optional (alpha values are also given in the text)

for (nm in names(s2)) {
  f <- save_csv(s2[[nm]], paste0("TableS2_", nm, ".csv"))
  index[[length(index) + 1]] <- data.frame(Item = "Table S2", Part = nm, File = f, Source = "development outputs")
}
if (length(s2) && requireNamespace("writexl", quietly = TRUE)) {
  f <- new_path(file.path(OUT_DIR, "TableS2_Development_phase_results.xlsx"))
  writexl::write_xlsx(lapply(s2, as.data.frame), f)
  index[[length(index) + 1]] <- data.frame(Item = "Table S2", Part = "all panels (one sheet each)", File = f, Source = "")
}

# ===========================================================================
# FIGURE S1 - error of the noncompartmental reference
# ===========================================================================
f_grid  <- latest_in(tab_dir, "^TableS3_Reference_NCA_Bias_Noise_Grid.*\\.csv$")
f_trunc <- latest_in(tab_dir, "^TableS3a_Reference_Truncation_Error_Development.*\\.csv$")
if (!is.na(f_grid) && !is.na(f_trunc)) {
  g <- rd(f_grid); g$noise <- 100 * g$Noise_Sigma
  gl <- rbind(data.frame(noise = g$noise, value = g$Oracle_vs_LogDown_rRMSE, Metric = "rRMSE of a perfect estimator"),
              data.frame(noise = g$noise, value = g$Oracle_vs_LogDown_out20, Metric = "Estimates outside \u00b120% (perfect estimator)"),
              data.frame(noise = g$noise, value = g$NCA_vs_True_Med_pct,     Metric = "Median bias of the noncompartmental AUC"))
  pA <- ggplot(gl, aes(noise, value, colour = Metric)) +
    geom_hline(yintercept = c(0, 20), linetype = c("solid", "dashed"), colour = "grey60") +
    geom_vline(xintercept = 40.6, linetype = "dotted", colour = "grey40") +
    annotate("text", x = 40.6, y = max(gl$value) * 0.55, label = "PSS-2G residual\nerror (40.6%)", hjust = 1.05, size = 3) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
    scale_colour_manual(values = c("rRMSE of a perfect estimator" = "#08519C",
                                   "Estimates outside \u00b120% (perfect estimator)" = "#6BAED6",
                                   "Median bias of the noncompartmental AUC" = "#E6550D"),
                        breaks = c("rRMSE of a perfect estimator", "Estimates outside \u00b120% (perfect estimator)",
                                   "Median bias of the noncompartmental AUC")) +
    labs(title = "A. Simulated profiles at the test-set sampling times",
         x = "Residual noise added to simulated concentrations (%)", y = "%", colour = NULL) +
    theme_s + guides(colour = guide_legend(ncol = 1))
  t3 <- rd(f_trunc)
  t3$Truncation <- ifelse(grepl("8h|8 h", t3[[1]]), "Truncated at 8 h", "Truncated at 6 h")
  tl <- rbind(data.frame(Truncation = t3$Truncation, value = t3$rRMSE_pct, Metric = "rRMSE", n = t3$n),
              data.frame(Truncation = t3$Truncation, value = t3$out20_pct, Metric = "Outside \u00b120%", n = t3$n))
  tl$Truncation <- paste0(tl$Truncation, "\n(n = ", tl$n, ")")
  tl$Truncation <- factor(tl$Truncation, levels = unique(tl$Truncation[order(!grepl("8 h", tl$Truncation))]))
  tl$Metric <- factor(tl$Metric, levels = c("rRMSE", "Outside \u00b120%"))
  pB <- ggplot(tl, aes(Truncation, value, fill = Metric)) +
    geom_hline(yintercept = 20, linetype = "dashed", colour = "grey60") +
    geom_col(position = position_dodge(0.7), width = 0.65) +
    geom_text(aes(label = sprintf("%.1f", value)), position = position_dodge(0.7), vjust = -0.4, size = 3) +
    scale_fill_manual(values = c("rRMSE" = "#08519C", "Outside \u00b120%" = "#9ECAE1"), breaks = c("rRMSE", "Outside \u00b120%")) +
    labs(title = "B. Truncated complete profiles (development set)",
         x = NULL, y = "% (vs. complete-profile reference)", fill = NULL) + theme_s
  p <- pA + pB + plot_layout(widths = c(1.5, 1))
  f <- save_fig(p, "FigureS1_Reference_error", 10.5, 4.6)
  index[[length(index) + 1]] <- data.frame(Item = "Figure S1", Part = "", File = f, Source = paste(basename(f_grid), basename(f_trunc), sep = " + "))
} else message("Figure S1: TableS3 / TableS3a not found in ", tab_dir)

# ===========================================================================
# FIGURE S2 - existing qualification figure (copied under its supplementary name)
# ===========================================================================
f_vpc <- latest_in(file.path(RUN_DIR, "figures"), "^Figure2_S12_HoldOut_pcVPC_NPDE.*\\.png$")
if (!is.na(f_vpc)) {
  for (ext in c("png", "pdf")) {
    src <- sub("\\.png$", paste0(".", ext), f_vpc)
    if (file.exists(src)) file.copy(src, new_path(file.path(OUT_DIR, paste0("FigureS2_PSS-2G_qualification_pcVPC_NPDE.", ext))))
  }
  index[[length(index) + 1]] <- data.frame(Item = "Figure S2", Part = "", File = file.path(OUT_DIR, "FigureS2_PSS-2G_qualification_pcVPC_NPDE.png"), Source = basename(f_vpc))
} else message("Figure S2: Figure2_S12_HoldOut_pcVPC_NPDE.png not found")

# ===========================================================================
# FIGURE S3 - agreement and relative Bland-Altman, 0-2-4-6-8 h (pre-specified estimators)
# ===========================================================================
f_ind <- latest_in(file.path(RUN_DIR, "audit_predictions"), "^Audit_Individual_Predictions_Master.*\\.csv$")
if (!is.na(f_ind)) {
  ind <- rd(f_ind); ind <- ind[ind$Schedule == "0-2-4-6-8h", ]
  cols <- c("01_FullBayes_S12_Median", "03b_Hybrid_Destere_lamMin_PreSpec", "08_ML_Sim10_SVM_Primary", "12_ML_S12_40_XGB_Amortized")
  cols <- intersect(cols, names(ind))
  d4 <- do.call(rbind, lapply(cols, function(cn) data.frame(Ref = ind$AUC_logdown, Pred = ind[[cn]], Method = lab_method(cn))))
  d4 <- d4[is.finite(d4$Pred) & is.finite(d4$Ref) & d4$Ref > 0, ]
  d4$Method <- factor(d4$Method, levels = lab_method(cols))
  d4$RelErr <- 100 * (d4$Pred - d4$Ref) / d4$Ref; d4$Mean <- (d4$Pred + d4$Ref) / 2
  ba <- do.call(rbind, lapply(split(d4, d4$Method), function(x)
    data.frame(Method = x$Method[1], m = mean(x$RelErr), lo = mean(x$RelErr) - 1.96 * sd(x$RelErr), hi = mean(x$RelErr) + 1.96 * sd(x$RelErr))))
  lim <- c(0, ceiling(max(c(d4$Ref, d4$Pred)) / 10) * 10)
  pA <- ggplot(d4, aes(Ref, Pred)) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.5) +
    geom_abline(slope = c(0.8, 1.2), intercept = 0, linetype = "dotted", colour = "grey45") +
    geom_point(alpha = 0.55, size = 1.2, colour = "#08519C") +
    facet_wrap(~ Method, nrow = 1) + coord_equal(xlim = lim, ylim = lim) +
    labs(title = sprintf("A. Estimated vs. reference AUC (0-2-4-6-8 h, n = %d occasions)", nrow(ind)),
         x = "Reference AUC (mg\u00b7h/L)", y = "Estimated AUC (mg\u00b7h/L)") + theme_s
  pB <- ggplot(d4, aes(Mean, RelErr)) +
    geom_hline(yintercept = c(-20, 20), linetype = "dotted", colour = "grey50") +
    geom_hline(data = ba, aes(yintercept = m), colour = "#08519C", linewidth = 0.6) +
    geom_hline(data = ba, aes(yintercept = lo), colour = "#CB181D", linetype = "dashed") +
    geom_hline(data = ba, aes(yintercept = hi), colour = "#CB181D", linetype = "dashed") +
    geom_point(alpha = 0.55, size = 1.2, colour = "grey20") +
    facet_wrap(~ Method, nrow = 1) +
    labs(title = "B. Relative Bland-Altman plots", x = "Mean of estimated and reference AUC (mg\u00b7h/L)",
         y = "Relative error (%)") + theme_s
  f <- save_fig(pA / pB, "FigureS3_Agreement_BlandAltman_0-2-4-6-8h", 11.5, 6.8)
  index[[length(index) + 1]] <- data.frame(Item = "Figure S3", Part = "", File = f, Source = basename(f_ind))
} else message("Figure S3: Audit_Individual_Predictions_Master.csv not found")

# ===========================================================================
# FIGURE S4 - primary reference vs truly complete profiles (> 9 h), TEST SET ONLY
# ===========================================================================
f_prim <- latest_in(tab_dir, "^Table3_Master_Comparison_HoldOut_Primary.*\\.csv$")
f_gt9  <- latest_in(tab_dir, "^TableS15_Complete_Profiles_gt9h_Pooled_and_Split.*\\.csv$")
if (!is.na(f_prim) && !is.na(f_gt9)) {
  pr <- rd(f_prim); g9 <- rd(f_gt9)
  pr <- pr[pr$Schedule %in% c("0-2-4-6-8h", "0-2-4-8h") &
           grepl("FullBayes_S12_Median|^03_MAP_BE_S12|lamMin|Sim10_XGB|S12_40_XGB|RealTrain806_SVM", pr$Method), ]
  g9 <- g9[g9$Subset == "3_HoldOut_gt9h" &
           grepl("FB_S12_Median|MAP_BE_S12|Hyb_lamMin|Sim10_XGB|S12_40_XGB|Real_SVM", g9$Method), ]
  mk <- function(d, tgt) cbind(data.frame(Schedule = sub("h$", " h", d$Schedule), Approach = lab_method(d$Method),
                                          rRMSE = d$rRMSE_pct, n = d$n_occ, Target = tgt), ci_parse(d$rRMSE_IC95))
  d3 <- rbind(mk(pr, "All test occasions, primary reference"),
              mk(g9, "Test occasions sampled beyond 9 h (no extrapolation)"))
  d3$Approach <- factor(d3$Approach, levels = rev(unique(lab_method(pr$Method))))
  d3$Target <- factor(d3$Target, levels = rev(unique(d3$Target)))
  p <- ggplot(d3, aes(x = Approach, y = rRMSE, colour = Target)) +
    geom_hline(yintercept = 20, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.35) +
    coord_flip() + facet_wrap(~ Schedule, ncol = 2, scales = "free_x") +
    scale_colour_manual(values = c("#E6550D", "#08519C")) +
    guides(colour = guide_legend(reverse = TRUE, ncol = 1)) +
    labs(x = NULL, y = "rRMSE (%) with 95% bootstrap CI", colour = NULL,
         caption = sprintf("Occasions beyond 9 h: n = %s per schedule (test set only).",
                           paste(unique(g9$n_occ), collapse = " / "))) + theme_s
  f <- save_fig(p, "FigureS4_Primary_vs_complete_profiles_gt9h", 10, 4.8)
  index[[length(index) + 1]] <- data.frame(Item = "Figure S4", Part = "", File = f, Source = paste(basename(f_prim), basename(f_gt9), sep = " + "))
} else message("Figure S4: Table3 / TableS15 not found")

# ===========================================================================
# FIGURE S5 - subgroups
# ===========================================================================
f_sub <- latest_in(tab_dir, "^TableS18_Subgroup_Stratifications.*\\.csv$")
if (!is.na(f_sub)) {
  s <- rd(f_sub)
  strat_lab <- c(Age_Grp = "Age", IND_clean = "Indication", COT_ciclo = "Cyclosporine", Center_Hub = "Hub",
                 ASSAY = "Assay", Known_Sex = "Sex recorded")
  s <- s[s$Stratum != "ASSAY", ]   # assay strata duplicate the hub strata (hub and assay are confounded)
  tr <- c(Rein = "kidney", Foie = "liver", CoeurPoumon = "heart-lung", Autre = "other", NonCiclo = "no",
          Ciclo = "yes", "Limoges ISBA Hub" = "Limoges (ISBA)", "Lyon Hub" = "Lyon", "Known Sex" = "known",
          "Unknown Sex" = "unknown", "<18 yr" = "< 18 years", ">=18 yr" = ">= 18 years")
  clean <- function(x) { x <- gsub("_", " ", sub("^[0-9]+_", "", x)); ifelse(x %in% names(tr), tr[x], x) }
  strat_lab["Known_Sex"] <- "Sex"
  s$Group <- paste0(strat_lab[s$Stratum], ": ", clean(s$Modality))
  s$Panel <- paste0(lab_method(s$Method), ", ", sub("h$", " h", s$Schedule))
  s$Label <- paste0(s$Group, " (n = ", s$n_occ, ")")
  s$Small <- s$n_occ < 10
  s$Group <- factor(s$Group, levels = rev(unique(s$Group)))
  base <- function(var, xl, ref) ggplot(s, aes(x = .data[[var]], y = Group, colour = Panel, shape = Small)) +
    geom_vline(xintercept = ref, linetype = "dashed", colour = "grey55") +
    geom_point(position = position_dodge(width = 0.7), size = 2) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("n >= 10", "n < 10"), name = NULL) +
    scale_colour_manual(values = c("#08519C", "#6BAED6", "#E6550D", "#31A354"), name = NULL) +
    labs(x = xl, y = NULL) + theme_s
  p <- (base("rMPE_pct", "rMPE (%)", 0) + labs(title = "A. Bias")) +
       (base("rRMSE_pct", "rRMSE (%)", 20) + labs(title = "B. Imprecision") + theme(axis.text.y = element_blank())) +
       plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.box = "vertical")
  f <- save_fig(p, "FigureS5_Subgroups", 10.5, 6.5)
  f_n <- save_csv(s[, c("Panel", "Group", "n_occ", "rMPE_pct", "rRMSE_pct", "MdAPE_pct", "out20_pct")], "FigureS5_Subgroups_values.csv")
  index[[length(index) + 1]] <- data.frame(Item = "Figure S5", Part = "", File = f, Source = basename(f_sub))
} else message("Figure S5: TableS18 not found")

# ===========================================================================
# Index of supplementary items -> files
# ===========================================================================
if (length(index)) {
  idx <- do.call(rbind, index)
  f_idx <- save_csv(idx, "Supplementary_index.csv")
  print(idx[, c("Item", "Part", "File")], row.names = FALSE)
} else { f_idx <- "(nothing written)"; message("No supplementary item could be built: check RUN_DIR.") }
message("\nAll supplementary items were written to: ", normalizePath(OUT_DIR), "\nIndex: ", f_idx)
