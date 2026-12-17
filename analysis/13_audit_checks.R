# =============================================================================
# 13_audit_checks - Data and pipeline integrity checks (audit items R-03 to R-07)
# -----------------------------------------------------------------------------
# Read-only checks of the objects produced by scripts 03-12. Nothing in the
# analysis is modified. Source: Audit_Claude.Rmd (blocks R-03 to R-07).
# Change from the notebook: R-05 now reads the raw covariates (X_*) from
# pre_work_train.csv, because pre_work_train_v4_mono.csv only holds the coded ones.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("13_audit_checks")
load_obj("res_tr", "res_te", "res_u_tr5", "res_u_5pt", "res_u_tr4", "res_u_4pt",
         "tab3_master_prim", "fp_match", "s12_list_diag")
DIR_AUDIT4 <- file.path(RUN_DIR, "audit_checks")

bloc <- function(titre, expr) {
  cat("\n\n==================== ", titre, " ====================\n", sep = "")
  tryCatch(expr, error = function(e) cat("ERROR:", conditionMessage(e), "\n"))
}

# R-03 - Occasions excluded before the split (all concentrations < 3 mg/L)
bloc("R-03 Excluded flat profiles", {
  load_obj("mg_occ", "mg_num")
  excl_keys  <- mg_occ %>% dplyr::filter(Eligibility == "Excluded_all_DV_lt3_mgL") %>% dplyr::select(ID, OCC)
  excl_indep <- excl_keys %>% dplyr::filter(!ID %in% unique(res_tr$ID))
  cat("Excluded occasions:", nrow(excl_keys), "| patients:", dplyr::n_distinct(excl_keys$ID), "\n")
  cat("Of which patients absent from development:", nrow(excl_indep), "occasions /",
      dplyr::n_distinct(excl_indep$ID), "patients\n")
  cat("Of which patients present in the held-out set:", sum(excl_indep$ID %in% res_te$ID), "occasions\n")
  write_csv_safe(excl_keys %>% dplyr::mutate(Patient_in_dev = ID %in% res_tr$ID),
                 file.path(DIR_AUDIT4, "R03_excluded_occasions.csv"))
  auc_excl <- mg_num %>%
    dplyr::semi_join(excl_keys, by = c("ID", "OCC")) %>%
    dplyr::filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0, TIME <= 12.25) %>%
    dplyr::mutate(CENS = if ("CENS" %in% names(.)) as.integer(trimws(as.character(CENS)) == "1") else 0L,
                  DV_eff = ifelse(CENS == 1L, DV / 2, DV)) %>%
    dplyr::group_by(ID, OCC) %>%
    dplyr::filter(dplyr::n() >= 2) %>%
    reframe(calc_nca_all(TIME, DV_eff, ii = 12))
  cat("Log-down NCA AUC of excluded occasions (mg.h/L):\n"); print(summary(auc_excl$AUC_logdown))
  cat("Share < 30 mg.h/L:", round(100 * mean(auc_excl$AUC_logdown < 30), 1), "%\n")
  write_csv_safe(auc_excl, file.path(DIR_AUDIT4, "R03_AUC_excluded_occasions.csv"))
})

# R-04 - Truly complete profiles: counts by last sampling time
bloc("R-04 Counts by t_last (C0 closure)", {
  strate_tlast <- function(df) df %>%
    dplyr::mutate(Strate = cut(t_last, c(-Inf, 8.25, 9, 11.75, Inf),
                               labels = c("<= 8.25 h", "8.25-9 h", "9-11.75 h (partial closure)",
                                          ">= 11.75 h (no closure)"))) %>%
    dplyr::count(Strate)
  tab_r04 <- dplyr::bind_rows(
    Train_5pts = strate_tlast(res_u_tr5), Test_5pts = strate_tlast(res_u_5pt),
    Train_4pts = strate_tlast(res_u_tr4), Test_4pts = strate_tlast(res_u_4pt),
    Test_all_profiles = strate_tlast(res_te), .id = "Cohort")
  print(tab_r04, n = Inf)
  write_csv_safe(tab_r04, file.path(DIR_AUDIT4, "R04_counts_by_t_last.csv"))
})

# R-05 - Covariate coding of the development file vs recoding from raw covariates
bloc("R-05 Covariate coding consistency", {
  recode_cov <- function(df) df %>% dplyr::mutate(
    PG_n = num_safe(X_postgreffe), IND_raw = trimws(as.character(X_indication)),
    SEX_raw = trimws(as.character(X_SEX)), CIC_bin = as.integer(trimws(as.character(X_COT_CICLO)) == "1"),
    PG_rec  = ifelse(IND_raw == "4" | is.na(PG_n), 0, exp(-pmax(PG_n, 0) / 60)),
    IND_rec = dplyr::case_when(IND_raw == "1" ~ "0_Rein", IND_raw == "2" ~ "1_Foie",
                               IND_raw == "3" ~ "2_CoeurPoumon", TRUE ~ "3_Autre"),
    SEX_rec = ifelse(SEX_raw == "0", "1_Sex0", "0_Ref"),
    CIC_rec = ifelse(CIC_bin == 1L, "1_Ciclo", "0_NonCiclo"))
  raw_tr <- read_delim_auto(F_TRAIN_RAW)
  c_id_raw <- find_col(names(raw_tr), c("#ID", "ID"))
  rec <- raw_tr %>% dplyr::mutate(ID = num_safe(.data[[c_id_raw]]), OCC = num_safe(OCC)) %>%
    recode_cov() %>% dplyr::group_by(ID, OCC) %>%
    dplyr::summarise(PG_rec = dplyr::first(PG_rec), IND_rec = dplyr::first(IND_rec),
                     SEX_rec = dplyr::first(SEX_rec), CIC_rec = dplyr::first(CIC_rec),
                     SEX_raw = dplyr::first(SEX_raw[!is.na(SEX_raw)]), .groups = "drop")
  chk_cov <- res_tr %>% dplyr::select(ID, OCC, PG_early_clean, IND_clean, SEX_0, COT_ciclo) %>%
    dplyr::left_join(rec, by = c("ID", "OCC"))
  res_r05 <- chk_cov %>% dplyr::summarise(
    n_occ = dplyr::n(), n_not_found = sum(is.na(IND_rec)),
    PG_max_abs_diff = max(abs(PG_early_clean - round(PG_rec, 6)), na.rm = TRUE),
    IND_diff = sum(IND_clean != IND_rec, na.rm = TRUE),
    SEX_diff = sum(SEX_0 != SEX_rec, na.rm = TRUE),
    CIC_diff = sum(COT_ciclo != CIC_rec, na.rm = TRUE))
  cat("Expected: 0 differences\n"); print(res_r05)
  cat("\nRaw sex coding per patient (development, rich occasions; 0 = male, 1 = female):\n")
  print(chk_cov %>% dplyr::distinct(ID, SEX_raw) %>% dplyr::count(SEX_raw))
  write_csv_safe(chk_cov, file.path(DIR_AUDIT4, "R05_covariates_detail.csv"))
})

# R-06 - Variance parameters and correlations of S12
bloc("R-06 S12 variance parameters", {
  dp <- read_delim_auto(F_S12_POP)
  lignes <- dp[grepl("^(corr_|omega_|gamma_)", dp[[1]]), ]
  print(lignes, n = Inf)
  cat("Number of corr_* lines:", sum(grepl("^corr_", dp[[1]])), "\n")
})

# R-07 - Same occasions for all methods, alignment, MCMC convergence
bloc("R-07 Counts per method and alignment", {
  chk_n <- tab3_master_prim %>% dplyr::group_by(Schedule) %>%
    dplyr::summarise(n_min = min(n_occ), n_max = max(n_occ), failures = sum(n_fail), .groups = "drop")
  print(chk_n)
  print(tab3_master_prim %>% dplyr::filter(n_fail > 0) %>% dplyr::select(Schedule, Method, n_occ, n_fail))
  cat("\nTest 1 - same n for all methods: ", ifelse(all(chk_n$n_min == chk_n$n_max), "OK", "FAILED"), "\n", sep = "")
  ok_align <- nrow(fp_match) == nrow(res_u_5pt) &&
    identical(paste(fp_match$ID, fp_match$OCC), paste(res_u_5pt$ID, res_u_5pt$OCC))
  cat("Test 2 - full profile / 5-sample alignment: ", ifelse(ok_align, "OK", "FAILED"), "\n", sep = "")
  cat("\nMCMC runs with R-hat >= 1.05:\n")
  print(dplyr::bind_rows(lapply(names(s12_list_diag), function(s)
    s12_list_diag[[s]] %>% dplyr::filter(used_mcmc == 1, rhat >= 1.05) %>%
      dplyr::transmute(Schedule = s, ID, OCC, rhat, ess))))
  write_csv_safe(chk_n, file.path(DIR_AUDIT4, "R07_counts_per_method.csv"))
})

stop_log(log_con)
