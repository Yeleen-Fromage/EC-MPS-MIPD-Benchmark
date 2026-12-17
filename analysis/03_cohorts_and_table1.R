# =============================================================================
# 03_cohorts_and_table1 - Development and held-out cohorts, flowchart, Table 1
# -----------------------------------------------------------------------------
# Builds the rich development (n = 806) and held-out (n = 203) cohorts and the
# primary/alternative NCA reference AUCs; audits eligibility, hub and assay.
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 1).
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("03_cohorts_and_table1")
check_inputs_main()
F_TEST_RAW <- F_TEST_RICH
sp_s12 <- load_s12_spec(F_S12_POP)

# 1.1 Load training rich cohort (n = 806 occasions, 428 patients)
tr_raw <- read_delim_auto(F_TRAIN_V4)
c_id_tr <- find_col(names(tr_raw), c("#ID", "ID"))

obs_tr <- tr_raw %>%
  mutate(
    ID   = num_safe(.data[[c_id_tr]]),
    OCC  = num_safe(OCC),
    TIME = num_safe(TIME),
    DV   = num_safe(DV),
    MDV  = num_safe(MDV),
    CENS = if ("CENS" %in% names(.)) as.integer(trimws(as.character(CENS)) == "1") else 0L
  ) %>%
  dplyr::filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0, TIME <= 12.25) %>%
  mutate(DV_eff = ifelse(CENS == 1L, DV / 2, DV))

occ_tr_rich <- obs_tr %>%
  group_by(ID, OCC) %>%
  summarise(n_pts = n(), t_last = max(TIME), .groups = "drop") %>%
  dplyr::filter(n_pts >= 6, t_last >= 6)

meta_tr <- tr_raw %>%
  mutate(ID = num_safe(.data[[c_id_tr]]), OCC = num_safe(OCC), AMT = num_safe(AMT),
         AGE = if ("X_AGE" %in% names(.)) num_safe(X_AGE) else NA_real_,
         PG_n = if ("X_postgreffe" %in% names(.)) num_safe(X_postgreffe) else NA_real_,
         IND_raw = if ("X_indication" %in% names(.)) trimws(as.character(X_indication)) else NA_character_,
         SEX_raw = if ("X_SEX" %in% names(.)) trimws(as.character(X_SEX)) else NA_character_,
         CIC_bin = if ("X_COT_CICLO" %in% names(.)) as.integer(trimws(as.character(X_COT_CICLO)) == "1") else 0L) %>%
  group_by(ID, OCC) %>%
  summarise(
    AMT            = first(AMT[!is.na(AMT) & AMT > 0]),
    AGE            = first(AGE[!is.na(AGE)]),
    PG_n           = first(PG_n[!is.na(PG_n)]),
    IND_raw        = first(IND_raw[!is.na(IND_raw)]),
    SEX_raw        = first(SEX_raw[!is.na(SEX_raw)]),
    CIC_bin        = first(CIC_bin[!is.na(CIC_bin)]),
    PG_early_clean = first(num_safe(PG_early_clean)),
    IND_clean      = first(trimws(as.character(IND_clean))),
    SEX_0          = first(trimws(as.character(SEX_0))),
    COT_ciclo      = first(trimws(as.character(COT_ciclo))),
    .groups        = "drop"
  )

res_tr <- obs_tr %>%
  semi_join(occ_tr_rich, by = c("ID", "OCC")) %>%
  group_by(ID, OCC) %>%
  reframe(calc_nca_all(TIME, DV_eff, ii = 12)) %>%
  left_join(meta_tr, by = c("ID", "OCC")) %>%
  dplyr::filter(!is.na(AMT), AUC_logdown > 0) %>%
  arrange(ID, OCC)

obs_tr_by <- obs_tr %>%
  semi_join(res_tr, by = c("ID", "OCC")) %>%
  mutate(key = paste(ID, OCC, sep = "_")) %>%
  group_split(key) %>%
  setNames(map_chr(., ~ .x$key[1]))

# 1.2 Load patient-held-out rich cohort (n = 203 occasions, 113 patients)
te_raw <- read_delim_auto(F_TEST_RAW)
c_id_te <- find_col(names(te_raw), c("#ID", "ID"))

te_clean <- te_raw %>%
  mutate(
    ID   = num_safe(.data[[c_id_te]]),
    OCC  = num_safe(OCC),
    TIME = num_safe(TIME),
    DV   = num_safe(DV),
    MDV  = num_safe(MDV),
    AGE  = if ("X_AGE" %in% names(.)) num_safe(X_AGE) else NA_real_,
    CENS = if ("CENS" %in% names(.)) as.integer(trimws(as.character(CENS)) == "1") else 0L,
    AMT  = num_safe(AMT),
    PG_n = num_safe(X_postgreffe),
    IND_raw = trimws(as.character(X_indication)),
    SEX_raw = trimws(as.character(X_SEX)),
    CIC_bin = as.integer(trimws(as.character(X_COT_CICLO)) == "1")
  ) %>%
  # Pre-specified exclusion: ID 291 OCC 1 (dosing interval II = 8 h != 12 h)
  dplyr::filter(!(ID == 291 & OCC == 1)) %>%
  mutate(
    SEX_raw        = ifelse(ID == 392 & OCC == 2, "0", SEX_raw),
    SEX_known      = SEX_raw %in% c("0", "1"),
    PG_early_clean = ifelse(IND_raw == "4" | is.na(PG_n), 0, exp(-pmax(PG_n, 0) / 60)),
    IND_clean      = case_when(IND_raw == "1" ~ "0_Rein", IND_raw == "2" ~ "1_Foie",
                               IND_raw == "3" ~ "2_CoeurPoumon", TRUE ~ "3_Autre"),
    SEX_0          = ifelse(SEX_raw == "0", "1_Sex0", "0_Ref"),
    COT_ciclo      = ifelse(CIC_bin == 1L, "1_Ciclo", "0_NonCiclo")
  )

obs_te_nca <- te_clean %>%
  dplyr::filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0) %>%
  mutate(DV_eff = ifelse(CENS == 1L, DV / 2, DV))
obs_te_mod <- obs_te_nca %>% dplyr::filter(TIME <= 12.25)

meta_te <- te_clean %>%
  group_by(ID, OCC) %>%
  summarise(
    AMT            = first(AMT[!is.na(AMT) & AMT > 0]),
    AGE            = first(AGE[!is.na(AGE)]),
    PG_n           = first(PG_n[!is.na(PG_n)]),
    IND_raw        = first(IND_raw[!is.na(IND_raw)]),
    SEX_raw        = first(SEX_raw[!is.na(SEX_raw)]),
    SEX_known      = first(SEX_known),
    CIC_bin        = first(CIC_bin[!is.na(CIC_bin)]),
    PG_early_clean = first(PG_early_clean),
    IND_clean      = first(IND_clean),
    SEX_0          = first(SEX_0),
    COT_ciclo      = first(COT_ciclo),
    .groups        = "drop"
  )

res_te <- obs_te_nca %>%
  group_by(ID, OCC) %>%
  reframe(calc_nca_all(TIME, DV_eff, ii = 12)) %>%
  left_join(meta_te, by = c("ID", "OCC")) %>%
  dplyr::filter(!is.na(AMT), AUC_logdown > 0) %>%
  arrange(ID, OCC)

obs_te_by <- obs_te_mod %>%
  semi_join(res_te, by = c("ID", "OCC")) %>%
  mutate(key = paste(ID, OCC, sep = "_")) %>%
  group_split(key) %>%
  setNames(map_chr(., ~ .x$key[1]))

# Verify zero patient overlap between training and held-out cohorts
stopifnot(length(intersect(res_tr$ID, res_te$ID)) == 0L)

# 1.3 Audit raw merged database for TRIPOD+AI flowchart, SOURCE, and assay mapping
if (file.exists(F_MERGED_RAW)) {
  mg_raw  <- read_delim_auto(F_MERGED_RAW)
  c_id_mg <- find_col(names(mg_raw), c("#ID", "ID"))
  c_src   <- find_col(names(mg_raw), c("SOURCE"))
  c_assay <- find_col(names(mg_raw), c("X_assayMethod"))

  mg_num <- mg_raw %>%
    mutate(
      ID     = num_safe(.data[[c_id_mg]]),
      OCC    = num_safe(OCC),
      TIME   = num_safe(TIME),
      MDV    = num_safe(MDV),
      DV     = num_safe(DV),
      AMT    = num_safe(AMT),
      SOURCE = if (!is.na(c_src))   trimws(as.character(.data[[c_src]]))   else "Unknown",
      ASSAY  = if (!is.na(c_assay)) trimws(as.character(.data[[c_assay]])) else "Unknown"
    )

  mg_amt <- mg_num %>%
    dplyr::filter(!is.na(AMT), AMT > 0) %>%
    group_by(ID, OCC) %>%
    summarise(AMT_dose = first(AMT), .groups = "drop")

  mg_occ <- mg_num %>%
    dplyr::filter(MDV == 0, !is.na(DV)) %>%
    group_by(ID, OCC) %>%
    summarise(
      SOURCE  = first(SOURCE[!is.na(SOURCE) & SOURCE != ""]),
      ASSAY   = first(ASSAY[!is.na(ASSAY) & ASSAY != ""]),
      n_obs   = n(),
      all_lt3 = all(DV < 3),
      .groups = "drop"
    ) %>%
    left_join(mg_amt, by = c("ID", "OCC")) %>%
    mutate(
      Center_Hub = ifelse(tolower(SOURCE) == "lyon", "Lyon_Hub", "Limoges_ISBA_Hub"),
      Eligibility = case_when(
        n_obs < 2 ~ "Excluded_lt2_samples",
        all_lt3   ~ "Excluded_all_DV_lt3_mgL",
        TRUE      ~ "Eligible_for_80_20_split"
      )
    )

  tab_flowchart <- mg_occ %>%
    group_by(Eligibility) %>%
    summarise(
      n_occ = n(), n_pat = n_distinct(ID),
      n_rich_ge6 = sum(n_obs >= 6),
      median_dose_mg = median(AMT_dose, na.rm = TRUE),
      .groups = "drop"
    )
  write_csv_safe(tab_flowchart, file.path(DIR_TABLES, "TableS1_TRIPOD_Eligibility_Flowchart.csv"))
  show_table(tab_flowchart, "Supplementary Table S1. Pre-Split Eligibility Audit (All DV < 3 mg/L Steady-State Filter)")

  map_src <- mg_occ %>% dplyr::select(ID, OCC, SOURCE, Center_Hub, ASSAY)
  res_tr <- res_tr %>% left_join(map_src, by = c("ID", "OCC"))
  res_te <- res_te %>% left_join(map_src, by = c("ID", "OCC"))
} else {
  res_tr <- res_tr %>% mutate(SOURCE = "NA", Center_Hub = "NA", ASSAY = "NA")
  res_te <- res_te %>% mutate(SOURCE = "NA", Center_Hub = "NA", ASSAY = "NA")
}

# 1.4 Table 1 Demographic and Clinical Summary (Training Rich vs Held-Out Rich)
summarize_cohort <- function(df, obs_df, lbl) {
  pat_df <- df %>% group_by(ID) %>% summarise(AGE = first(AGE), SEX_raw = first(SEX_raw), .groups = "drop")
  n_s_occ <- obs_df %>% semi_join(df, by = c("ID", "OCC")) %>% count(ID, OCC)
  tibble(
    Cohort                 = lbl,
    Patients_n             = nrow(pat_df),
    Occasions_n            = nrow(df),
    Observations_n         = sum(n_s_occ$n),
    BLQ_pct                = round(100 * mean(obs_df$CENS[obs_df$ID %in% df$ID] == 1L, na.rm = TRUE), 2),
    Samples_per_occ_medIQR = sprintf("%.1f [%.1f; %.1f]", median(n_s_occ$n), quantile(n_s_occ$n, 0.25), quantile(n_s_occ$n, 0.75)),
    Complete_gt9h_n_pct    = sprintf("%d (%.1f%%)", sum(df$t_last > 9 & df$has_c0), 100 * mean(df$t_last > 9 & df$has_c0)),
    Age_yr_medIQR          = sprintf("%.1f [%.1f; %.1f]", median(pat_df$AGE, na.rm = TRUE), quantile(pat_df$AGE, 0.25, na.rm = TRUE), quantile(pat_df$AGE, 0.75, na.rm = TRUE)),
    Pediatric_lt18_n_pct   = sprintf("%d (%.1f%%)", sum(pat_df$AGE < 18, na.rm = TRUE), 100 * mean(pat_df$AGE < 18, na.rm = TRUE)),
    Male_Sex0_pct          = round(100 * mean(pat_df$SEX_raw == "0", na.rm = TRUE), 1),
    Dose_mg_medIQR         = sprintf("%.0f [%.0f; %.0f]", median(df$AMT), quantile(df$AMT, 0.25), quantile(df$AMT, 0.75)),
    Kidney_Ind_pct         = round(100 * mean(df$IND_clean == "0_Rein"), 1),
    CsA_Cotreatment_n_pct  = sprintf("%d (%.1f%%)", sum(df$COT_ciclo == "1_Ciclo"), 100 * mean(df$COT_ciclo == "1_Ciclo")),
    Lyon_Hub_pct           = round(100 * mean(df$Center_Hub == "Lyon_Hub", na.rm = TRUE), 1),
    AUC_logdown_medIQR     = sprintf("%.1f [%.1f; %.1f]", median(df$AUC_logdown), quantile(df$AUC_logdown, 0.25), quantile(df$AUC_logdown, 0.75))
  )
}

tab1_demo <- bind_rows(
  summarize_cohort(res_tr, obs_tr,     "Training_Rich (n=806)"),
  summarize_cohort(res_te, obs_te_mod, "HoldOut_Rich (n=203)")
)
write_csv_safe(tab1_demo, file.path(DIR_TABLES, "Table1_Cohort_Characteristics.csv"))
show_table(t(tab1_demo), "Table 1. Demographic, Clinical, and Analytical Characteristics of Rich Cohorts")
# -----------------------------------------------------------------------------
# 1.5 Complete Table 1 (demographics from the raw partition files, which contain
#     the X_ covariates absent from pre_work_train_v4_mono.csv).
# Source: myfo_nov_26_nouveau_modele.Rmd, chunk 'VOLET 1 [YF2] : TABLE 1' (verbatim).
# -----------------------------------------------------------------------------
if (file.exists(F_TRAIN_RAW)) {
fmt_med_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return("NA")
  sprintf("%.1f [%.1f ; %.1f] (%.1f-%.1f)",
          median(x), quantile(x, 0.25), quantile(x, 0.75), min(x), max(x))
}

# ============================================================
# VOLET 1 [YF2] : TABLE 1 DEMOGRAPHIQUE COMPLETE
# ============================================================
preparer_base_t1 <- function(df_raw, clean_test = FALSE) {
  c_id  <- trouver_col(names(df_raw), c("#ID", "ID"))
  c_occ <- trouver_col(names(df_raw), c("OCC"))
  c_amt <- trouver_col(names(df_raw), c("AMT"))
  out <- df_raw %>%
    mutate(
      ID   = num_safe(.data[[c_id]]),
      OCC  = num_safe(.data[[c_occ]]),
      TIME = num_safe(TIME),
      DV   = num_safe(DV),
      MDV  = num_safe(MDV),
      CENS = if ("CENS" %in% names(.)) as.integer(trimws(as.character(CENS)) == "1") else 0L,
      AMT  = num_safe(.data[[c_amt]]),
      AGE  = if ("X_AGE" %in% names(.)) num_safe(X_AGE) else NA_real_,
      PG   = if ("X_postgreffe" %in% names(.)) num_safe(X_postgreffe) else NA_real_,
      IND  = if ("X_indication" %in% names(.)) trimws(as.character(X_indication)) else NA_character_,
      SEX  = if ("X_SEX" %in% names(.)) trimws(as.character(X_SEX)) else NA_character_,
      CIC  = if ("X_COT_CICLO" %in% names(.)) as.integer(trimws(as.character(X_COT_CICLO)) == "1") else NA_integer_,
      ASS  = if ("X_assayMethod" %in% names(.)) trimws(as.character(X_assayMethod)) else NA_character_
    )
  if (clean_test) {
    out <- out %>%
      filter(!(ID == 291 & OCC == 1)) %>%
      mutate(SEX = ifelse(ID == 392 & OCC == 2, "0", SEX))
  }
  out
}

resumer_cohorte_t1 <- function(df, nom_col) {
  obs <- df %>% filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0, TIME <= 12.25)
  occ_stat <- obs %>%
    group_by(ID, OCC) %>%
    summarise(n_pts = n(), t_last = max(TIME), has_c0 = any(abs(TIME) <= 1e-4), .groups = "drop")
  occ_meta <- df %>%
    group_by(ID, OCC) %>%
    summarise(
      AMT = first(AMT[!is.na(AMT) & AMT > 0]),
      AGE = first(AGE[!is.na(AGE)]),
      PG  = first(PG[!is.na(PG)]),
      IND = first(IND[!is.na(IND)]),
      SEX = first(SEX[!is.na(SEX)]),
      CIC = first(CIC[!is.na(CIC)]),
      ASS = first(ASS[!is.na(ASS)]),
      .groups = "drop"
    ) %>%
    inner_join(occ_stat, by = c("ID", "OCC"))

  pat_meta <- occ_meta %>% group_by(ID) %>% slice(1) %>% ungroup()
  n_occ <- nrow(occ_meta); n_pat <- nrow(pat_meta); n_obs <- nrow(obs)

  tibble(
    Variable = c(
      "Patients (n)", "Occasions (n)", "Observations <=12.25h (n)",
      "Observations BLQ <0.5 mg/L, n (%)",
      "Prelevements par occasion, med [IQR] (min-max)",
      "Profils complets >9h avec T0, n (%)",
      "Age (ans, patients), med [IQR] (min-max)",
      "Pediatrie <18 ans (patients), n (%)",
      "Sexe code 0 (patients), n (%)",
      "Sexe code 1 (patients), n (%)",
      "Sexe manquant/-1 (patients), n (%)",
      "Dose unitaire (mg, occasions), med [IQR] (min-max)",
      "Delai post-greffe (j, hors ind. 4), med [IQR] (min-max)",
      "Indication 1 - Rein (occasions), n (%)",
      "Indication 2 - Foie (occasions), n (%)",
      "Indication 3 - Coeur-Poumon (occasions), n (%)",
      "Indication 4 - Autre (occasions), n (%)",
      "Co-traitement Ciclosporine (occasions), n (%)",
      "Dosage HPLC/MS (occasions), n (%)",
      "Dosage Immunoessai/Autre (occasions), n (%)"
    ),
    !!nom_col := c(
      as.character(n_pat), as.character(n_occ), as.character(n_obs),
      sprintf("%d (%.1f%%)", sum(obs$CENS == 1L), 100 * mean(obs$CENS == 1L)),
      fmt_med_iqr(occ_meta$n_pts),
      sprintf("%d (%.1f%%)", sum(occ_meta$has_c0 & occ_meta$t_last > 9), 100 * mean(occ_meta$has_c0 & occ_meta$t_last > 9)),
      fmt_med_iqr(pat_meta$AGE),
      sprintf("%d (%.1f%%)", sum(pat_meta$AGE < 18, na.rm = TRUE), 100 * mean(pat_meta$AGE < 18, na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(pat_meta$SEX == "0", na.rm = TRUE), 100 * mean(pat_meta$SEX == "0", na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(pat_meta$SEX == "1", na.rm = TRUE), 100 * mean(pat_meta$SEX == "1", na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(!(pat_meta$SEX %in% c("0", "1")), na.rm = TRUE), 100 * mean(!(pat_meta$SEX %in% c("0", "1")), na.rm = TRUE)),
      fmt_med_iqr(occ_meta$AMT),
      fmt_med_iqr(occ_meta$PG[occ_meta$IND != "4"]),
      sprintf("%d (%.1f%%)", sum(occ_meta$IND == "1", na.rm = TRUE), 100 * mean(occ_meta$IND == "1", na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(occ_meta$IND == "2", na.rm = TRUE), 100 * mean(occ_meta$IND == "2", na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(occ_meta$IND == "3", na.rm = TRUE), 100 * mean(occ_meta$IND == "3", na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(!(occ_meta$IND %in% c("1", "2", "3")), na.rm = TRUE), 100 * mean(!(occ_meta$IND %in% c("1", "2", "3")), na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(occ_meta$CIC == 1L, na.rm = TRUE), 100 * mean(occ_meta$CIC == 1L, na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(occ_meta$ASS == "1", na.rm = TRUE), 100 * mean(occ_meta$ASS == "1", na.rm = TRUE)),
      sprintf("%d (%.1f%%)", sum(occ_meta$ASS != "1", na.rm = TRUE), 100 * mean(occ_meta$ASS != "1", na.rm = TRUE))
    )
  )
}

df_tr_all  <- preparer_base_t1(lire_mlx(F_TRAIN_RAW), clean_test = FALSE)
occ_tr_r   <- df_tr_all %>% filter(MDV == 0, !is.na(DV), TIME >= 0, TIME <= 12.25) %>%
  group_by(ID, OCC) %>% summarise(n_pts = n(), t_last = max(TIME), .groups = "drop") %>%
  filter(n_pts >= 6, t_last >= 6)
df_tr_rich <- df_tr_all %>% semi_join(occ_tr_r, by = c("ID", "OCC"))

df_te_rich <- preparer_base_t1(lire_mlx(F_TEST_RICH), clean_test = TRUE)
has_te_all <- !is.null(F_TEST_ALL) && file.exists(F_TEST_ALL)
df_te_all  <- if (has_te_all) preparer_base_t1(lire_mlx(F_TEST_ALL), clean_test = TRUE) else df_te_rich

df_tot_all <- bind_rows(
  df_tr_all %>% mutate(ID = paste0("TR_", ID)),
  df_te_all %>% mutate(ID = paste0("TE_", ID))
)

t1 <- resumer_cohorte_t1(df_tr_all, "Train_Totale") %>%
  left_join(resumer_cohorte_t1(df_tr_rich, "Train_Riche_806"), by = "Variable") %>%
  left_join(resumer_cohorte_t1(df_te_all,  if (has_te_all) "Test_Totale" else "Test_Riche_seule"), by = "Variable") %>%
  left_join(resumer_cohorte_t1(df_te_rich, "Test_Riche_203"), by = "Variable") %>%
  left_join(resumer_cohorte_t1(df_tot_all, "Base_Totale"), by = "Variable")

  write_csv_safe(t1, file.path(DIR_TABLES, "Table1_Complete_Demographics.csv"))
  print_block(t1, "Table 1 (complete demographics)")
} else {
  message("F_TRAIN_RAW not found: complete Table 1 skipped.")
}


save_obj(res_tr, res_te, obs_tr, obs_tr_by, obs_te_nca, obs_te_mod, obs_te_by, tab1_demo)
if (exists("mg_occ")) save_obj(mg_occ, mg_num)

stop_log(log_con)
