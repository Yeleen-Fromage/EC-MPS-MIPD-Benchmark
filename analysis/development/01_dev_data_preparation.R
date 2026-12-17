# =============================================================================
# 01_dev_data_preparation - Development dataset for Monolix (pre_work_train_v4_mono.csv)
# -----------------------------------------------------------------------------
# pre_work_train.csv (80% development partition, all occasions)
#   -> v2: 8 recoded covariates + observation type (assay)          [chunk "ETAPE 2 SUPERPOSITION", section 1]
#   -> v3: non-significant categories merged, log(age) removed      [chunk "ETAPE 3B PARCIMONIE", section 1]
#   -> v4_mono: single-output dataset used to estimate S12          [chunk "ETAPE 4", section 3]
# Source: myfo_nov_26_nouveau_modele.Rmd (verbatim ports, paths adapted).
# The regenerated file is compared, value by value, with the frozen F_TRAIN_V4.
# Sex coding in the raw data: X_SEX 0 = male, 1 = female. SEX_0 = "1_Sex0" = male;
# unknown sex is assigned to the reference category "0_Ref" together with women.
# =============================================================================
source("analysis/00_setup.R")
if (!isTRUE(RUN_DEV_DATA_PREPARATION)) {
  message("RUN_DEV_DATA_PREPARATION = FALSE in config/config.R: 01_dev_data_preparation skipped.")
} else {
  log_con <- start_log("01_dev_data_preparation")
  tryCatch(local({
dir_out <- file.path(DIR_DEV, "data_preparation")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

# ---- v2 ----
base_raw <- lire_mlx(F_TRAIN_RAW)   # [ported: path adapted]
c_id     <- trouver_col(names(base_raw), c("#ID", "ID"))
c_occ    <- trouver_col(names(base_raw), c("OCC"))
c_amt    <- trouver_col(names(base_raw), c("AMT"))

base_v2 <- base_raw %>%
  mutate(
    ID_num    = num_safe(.data[[c_id]]),
    OCC_num   = num_safe(.data[[c_occ]]),
    TIME_num  = num_safe(TIME),
    DV_num    = num_safe(DV),
    MDV_num   = num_safe(MDV),
    CENS_num  = if ("CENS" %in% names(.)) as.integer(trimws(as.character(CENS)) == "1") else 0L,
    AMT_num   = num_safe(.data[[c_amt]]),
    IND_raw   = trimws(as.character(X_indication)),
    SEX_raw   = trimws(as.character(X_SEX)),
    ASSAY_raw = trimws(as.character(X_assayMethod)),
    PG_num    = num_safe(X_postgreffe),
    AGE_num   = num_safe(X_AGE),
    CIC_bin   = as.integer(trimws(as.character(X_COT_CICLO)) == "1"),
    ABS_bin   = as.integer(trimws(as.character(X_COT_ABS)) == "1")
  ) %>%
  mutate(
    YTYPE_num      = ifelse(ASSAY_raw == "1", 1L, 2L),
    YTYPE_str      = ifelse(MDV_num == 1, ".", as.character(YTYPE_num)),
    PG_early_clean = ifelse(IND_raw == "4" | is.na(PG_num), 0, exp(-pmax(PG_num, 0) / 60)),
    log_AGE        = log(replace_na(AGE_num, median(AGE_num, na.rm = TRUE)) / 50),
    IND_clean      = case_when(
      IND_raw == "1" ~ "0_Rein",
      IND_raw == "2" ~ "1_Foie",
      IND_raw == "3" ~ "2_CoeurPoumon",
      TRUE           ~ "3_Autre"
    ),
    SEX_clean      = case_when(
      SEX_raw == "1" ~ "0_Sex1",
      SEX_raw == "0" ~ "1_Sex0",
      TRUE           ~ "2_SexNA"
    ),
    COT_clean      = case_when(
      CIC_bin == 1L ~ "1_Ciclo",
      ABS_bin == 1L ~ "2_AucunIS",
      TRUE          ~ "0_AutreIS"
    )
  )

df_mlx_export <- base_v2 %>%
  transmute(
    ID             = ID_num,
    OCC            = OCC_num,
    TIME           = TIME,
    DV             = DV,
    MDV            = MDV,
    CENS           = CENS,
    LIMIT          = LIMIT,
    AMT            = .data[[c_amt]],
    SS             = SS,
    II             = II,
    YTYPE          = YTYPE_str,
    PG_early_clean = round(PG_early_clean, 6),
    log_AGE        = round(log_AGE, 6),
    IND_clean      = IND_clean,
    SEX_clean      = SEX_clean,
    COT_clean      = COT_clean
  )

f_data_v2 <- file.path(dir_out, "pre_work_train_v2.csv")   # [ported: path adapted]
write_csv(df_mlx_export, f_data_v2, na = ".")

# ---- v3 (from v2 read back from disk, as in the notebook) ----
df_v2 <- lire_mlx(f_data_v2)
df_v3 <- df_v2 %>%
  transmute(
    ID             = ID,
    OCC            = OCC,
    TIME           = TIME,
    DV             = DV,
    MDV            = MDV,
    CENS           = CENS,
    LIMIT          = LIMIT,
    AMT            = AMT,
    YTYPE          = YTYPE,
    PG_early_clean = PG_early_clean,
    IND_clean      = IND_clean,
    SEX_0          = ifelse(trimws(as.character(SEX_clean)) == "1_Sex0", "1_Sex0", "0_Ref"),
    COT_ciclo      = ifelse(trimws(as.character(COT_clean)) == "1_Ciclo", "1_Ciclo", "0_NonCiclo")
  )

f_data_v3 <- file.path(dir_out, "pre_work_train_v3_elague.csv")   # [ported: path adapted]
write_csv(df_v3, f_data_v3, na = ".")

# ---- v4_mono (from v2) ----
df_v4_mono <- df_v2 %>%
  transmute(
    ID             = ID,
    OCC            = OCC,
    TIME           = TIME,
    DV             = DV,
    MDV            = MDV,
    CENS           = CENS,
    LIMIT          = LIMIT,
    AMT            = AMT,
    PG_early_clean = PG_early_clean,
    IND_clean      = IND_clean,
    SEX_0          = ifelse(trimws(as.character(SEX_clean)) == "1_Sex0", "1_Sex0", "0_Ref"),
    COT_ciclo      = ifelse(trimws(as.character(COT_clean)) == "1_Ciclo", "1_Ciclo", "0_NonCiclo"),
    ASSAY_imm      = ifelse(trimws(as.character(YTYPE)) == "1", "0_HPLC", "1_Immuno")
  )
# Remplir ASSAY_imm proprement sur lignes de dose (YTYPE == ".") par occasion
assay_map <- df_v2 %>%
  mutate(ID_n = num_safe(ID), OCC_n = num_safe(OCC), YT = trimws(as.character(YTYPE))) %>%
  filter(YT %in% c("1", "2")) %>% group_by(ID_n, OCC_n) %>%
  summarise(ASSAY_occ = ifelse(first(YT) == "1", "0_HPLC", "1_Immuno"), .groups = "drop")

df_v4_mono <- df_v4_mono %>%
  mutate(ID_n = num_safe(ID), OCC_n = num_safe(OCC)) %>%
  left_join(assay_map, by = c("ID_n", "OCC_n")) %>%
  mutate(ASSAY_imm = replace_na(ASSAY_occ, "1_Immuno")) %>%
  select(-ID_n, -OCC_n, -ASSAY_occ)

f_data_v4_mono <- file.path(dir_out, "pre_work_train_v4_mono.csv")   # [ported: path adapted]
write_csv(df_v4_mono, f_data_v4_mono, na = ".")

# ---- Comparison with the frozen dataset used for S12 and all analyses ----
if (file.exists(F_TRAIN_V4)) {
  new_v4 <- lire_mlx(f_data_v4_mono)
  old_v4 <- lire_mlx(F_TRAIN_V4)
  same_dim  <- identical(dim(new_v4), dim(old_v4))
  same_cols <- identical(names(new_v4), names(old_v4))
  n_diff <- if (same_dim && same_cols) sum(mapply(function(a, b) sum(!(a == b | (is.na(a) & is.na(b))), na.rm = TRUE), new_v4, old_v4)) else NA
  chk <- tibble(Check = c("Same dimensions", "Same columns", "Number of differing cells"),
                Result = c(as.character(same_dim), as.character(same_cols), as.character(n_diff)))
  afficher_bloc(chk, "REGENERATED v4_mono vs FROZEN pre_work_train_v4_mono.csv (expected: TRUE, TRUE, 0)")
  write_csv(chk, file.path(dir_out, "check_v4_regenerated_vs_frozen.csv"))
}
  }), finally = stop_log(log_con))
}
