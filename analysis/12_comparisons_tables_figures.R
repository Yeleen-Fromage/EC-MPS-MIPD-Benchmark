# =============================================================================
# 12_comparisons_tables_figures - Master comparison tables, paired tests, clinical decisions, figures
# -----------------------------------------------------------------------------
# Table 3 (all approaches, primary and alternative references), Table 4 inputs
# (paired bootstrap / TOST), complete profiles > 9 h, 180-mg dose simulation,
# subgroups, Figures 3-4, and the additional paired comparisons used in the manuscript.
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 7, lines 2011-2296; Audit_Claude.Rmd R-08).
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("12_comparisons_tables_figures")
load_obj("res_u_5pt", "res_u_4pt", "res_u_6h", "res_u_full", "res_u_tr5", "res_u_tr4",
         "hyb_5pt", "hyb_4pt", "ml_5pt", "ml_4pt", "ml_6h")

# ============================================================
# 7.1 MASTER COMPARISON TABLES (PRIMARY, LINEAR, NO-C0, CALIBRATION)
# ============================================================
build_master_suite <- function(te_df, hyb_o, ml_o, sc_lbl) {
  preds <- list(
    "01_FullBayes_S12_Median"     = te_df$auc_fb_med,
    "02_FullBayes_S12_Mean"       = te_df$auc_fb_mean,
    "03_MAP_BE_S12"               = te_df$auc_map,
    "04_MAP_BE_Chen2018"          = te_df$auc_map_chen,
    "05_MAP_BE_Winter2008"        = te_df$auc_map_winter,
    "06_MAP_BE_Fromage2024"       = te_df$auc_map_fromage,
    "07_MLR_RealTrain806"         = ml_o$mlr$te,
    "08_ML_Sim10_SVM_Primary"     = ml_o$s10$te_svm,
    "09_ML_Sim10_XGB"             = ml_o$s10$te_xgb,
    "10_ML_Sim40_SVM"             = ml_o$s40$te_svm,
    "11_ML_Sim40_XGB"             = ml_o$s40$te_xgb,
    "12_ML_S12_40_XGB_Amortized"  = ml_o$s1240$te_xgb,
    "13_ML_LOGO_NoS12_XGB"        = ml_o$nos12$te_xgb,
    "14_ML_RealTrain806_SVM"      = ml_o$real$te_svm,
    "15_ML_RealTrain806_XGB"      = ml_o$real$te_xgb
  )
  if (!is.null(hyb_o)) {
    preds <- c(preds[1:3],
               list("03b_Hybrid_Destere_lamMin_PreSpec" = hyb_o$te_min,
                    "03c_Hybrid_Destere_lam1se_PostHoc" = hyb_o$te_1se),
               preds[4:length(preds)])
  }

  t_prim <- map_dfr(names(preds), ~ calc_reg_boot(preds[[.x]], te_df$AUC_logdown,      te_df$ID, tibble(Schedule = sc_lbl, Ref = "Primary_LogDown", Method = .x)))
  t_lin  <- map_dfr(names(preds), ~ calc_reg_boot(preds[[.x]], te_df$AUC_lin,          te_df$ID, tibble(Schedule = sc_lbl, Ref = "Linear_Trap",     Method = .x)))
  t_noc0 <- map_dfr(names(preds), ~ calc_reg_boot(preds[[.x]], te_df$AUC_12_noC0_tail, te_df$ID, tibble(Schedule = sc_lbl, Ref = "NoC0_ExpTail",    Method = .x)))
  t_cls  <- map_dfr(names(preds), ~ calc_3class_metrics(preds[[.x]], te_df$AUC_logdown, tibble(Schedule = sc_lbl, Method = .x)))
  t_cal  <- map_dfr(names(preds), function(nm) {
    p <- preds[[nm]]; r <- te_df$AUC_logdown; ok <- is.finite(p) & p > 0 & r > 0
    fl <- lm(log(r[ok]) ~ log(p[ok])); fn <- lm(r[ok] ~ p[ok])
    tibble(Schedule = sc_lbl, Method = nm,
           Log_Slope = round(coef(fl)[2], 3), Log_Intercept = round(coef(fl)[1], 3),
           Lin_Slope = round(coef(fn)[2], 3), Lin_Intercept = round(coef(fn)[1], 2))
  })
  # Individual-level audit export
  ind_df <- tibble(Schedule = sc_lbl, ID = te_df$ID, OCC = te_df$OCC, AMT = te_df$AMT,
                   Center_Hub = te_df$Center_Hub, ASSAY = te_df$ASSAY, t_last = te_df$t_last,
                   AUC_logdown = te_df$AUC_logdown, AUC_lin = te_df$AUC_lin,
                   AUC_0_8_obs = te_df$AUC_0_8_obs, AUC_12_noC0_tail = te_df$AUC_12_noC0_tail) %>%
    bind_cols(as_tibble(preds))

  list(prim = t_prim, lin = t_lin, noc0 = t_noc0, cls = t_cls, cal = t_cal, ind = ind_df)
}

suite_5pt <- build_master_suite(res_u_5pt, hyb_5pt, ml_5pt, "0-2-4-6-8h")
suite_4pt <- build_master_suite(res_u_4pt, hyb_4pt, ml_4pt, "0-2-4-8h")
suite_6h  <- build_master_suite(res_u_6h,  NULL,    ml_6h,  "0-2-4-6h")

tab3_master_prim <- bind_rows(suite_5pt$prim, suite_4pt$prim, suite_6h$prim)
tab3_master_noc0 <- bind_rows(suite_5pt$noc0, suite_4pt$noc0, suite_6h$noc0)
tab4_master_cls  <- bind_rows(suite_5pt$cls,  suite_4pt$cls,  suite_6h$cls)
tab_master_cal   <- bind_rows(suite_5pt$cal,  suite_4pt$cal,  suite_6h$cal)
df_audit_ind     <- bind_rows(suite_5pt$ind,  suite_4pt$ind,  suite_6h$ind)

write_csv_safe(tab3_master_prim, file.path(DIR_TABLES, "Table3_Master_Comparison_HoldOut_Primary.csv"))
write_csv_safe(tab3_master_noc0, file.path(DIR_TABLES, "TableS13_Master_Comparison_NoC0_ExpTail.csv"))
# Added: the linear-trapezoidal reference table was computed but not exported in the notebook
tab3_master_lin <- bind_rows(suite_5pt$lin, suite_4pt$lin, suite_6h$lin)
write_csv_safe(tab3_master_lin, file.path(DIR_TABLES, "TableS13b_Master_Comparison_Linear_Trapezoidal.csv"))
write_csv_safe(tab4_master_cls,  file.path(DIR_TABLES, "Table4_Clinical_Classification_3Classes.csv"))
write_csv_safe(tab_master_cal,   file.path(DIR_TABLES, "TableS14_Calibration_Slopes.csv"))
write_csv_safe(df_audit_ind,     file.path(DIR_AUDIT,  "Audit_Individual_Predictions_Master.csv"))

show_table(tab3_master_prim %>% dplyr::select(Schedule, Method, n_occ, rMPE_pct, rRMSE_IC95, MdAPE_pct, out20_IC95),
           "Table 3. Unified Master Benchmark on the Patient-Held-Out Cohort (Primary Log-Down Reference)")

# ============================================================
# 7.2 TRULY COMPLETE PROFILES (> 9 h): POOLED & SEPARATED (TRAIN OOF VS HOLD-OUT)
# ============================================================
eval_gt9h_split_and_pool <- function(tr_df, te_df, hyb_o, ml_o, sc_lbl) {
  i_tr <- which(tr_df$t_last > 9); i_te <- which(te_df$t_last > 9)
  run_sub <- function(lbl_p, ref_v, id_v, plist) {
    map_dfr(names(plist), ~ calc_reg_boot(plist[[.x]], ref_v, id_v, tibble(Schedule = sc_lbl, Subset = lbl_p, Method = .x)))
  }
  p_tr <- list("1_FB_S12_Median" = tr_df$auc_fb_med[i_tr], "2_FB_S12_Mean" = tr_df$auc_fb_mean[i_tr],
               "3_MAP_BE_S12" = tr_df$auc_map[i_tr], "4_Hyb_lamMin_OOF" = hyb_o$oof_min[i_tr],
               "5_Hyb_lam1se_OOF" = hyb_o$oof_1se[i_tr], "6_ML_Sim10_XGB" = ml_o$s10$tr_xgb[i_tr],
               "7_ML_S12_40_XGB" = ml_o$s1240$tr_xgb[i_tr], "8_ML_Real_SVM_OOF" = ml_o$real$oof_svm[i_tr],
               "9_ML_Real_XGB_OOF" = ml_o$real$oof_xgb[i_tr])
  p_te <- list("1_FB_S12_Median" = te_df$auc_fb_med[i_te], "2_FB_S12_Mean" = te_df$auc_fb_mean[i_te],
               "3_MAP_BE_S12" = te_df$auc_map[i_te], "4_Hyb_lamMin_OOF" = hyb_o$te_min[i_te],
               "5_Hyb_lam1se_OOF" = hyb_o$te_1se[i_te], "6_ML_Sim10_XGB" = ml_o$s10$te_xgb[i_te],
               "7_ML_S12_40_XGB" = ml_o$s1240$te_xgb[i_te], "8_ML_Real_SVM_OOF" = ml_o$real$te_svm[i_te],
               "9_ML_Real_XGB_OOF" = ml_o$real$te_xgb[i_te])
  p_all <- Map(c, p_tr, p_te)
  bind_rows(
    run_sub("1_Pooled_gt9h",   c(tr_df$AUC_logdown[i_tr], te_df$AUC_logdown[i_te]), c(tr_df$ID[i_tr], te_df$ID[i_te]), p_all),
    run_sub("2_Train_OOF_gt9h", tr_df$AUC_logdown[i_tr], tr_df$ID[i_tr], p_tr),
    run_sub("3_HoldOut_gt9h",   te_df$AUC_logdown[i_te], te_df$ID[i_te], p_te)
  )
}

tab_gt9h_all <- bind_rows(
  eval_gt9h_split_and_pool(res_u_tr5, res_u_5pt, hyb_5pt, ml_5pt, "0-2-4-6-8h"),
  eval_gt9h_split_and_pool(res_u_tr4, res_u_4pt, hyb_4pt, ml_4pt, "0-2-4-8h")
)
write_csv_safe(tab_gt9h_all, file.path(DIR_TABLES, "TableS15_Complete_Profiles_gt9h_Pooled_and_Split.csv"))
show_table(tab_gt9h_all %>% dplyr::filter(Subset == "1_Pooled_gt9h") %>%
             dplyr::select(Schedule, Method, n_occ, n_pat, rMPE_pct, rRMSE_IC95, MdAPE_pct, out20_IC95),
           "Supplementary Table S15. Performance on Truly Complete Profiles (> 9 h, Zero Extrapolation)")

# ============================================================
# 7.3 PAIRED BOOTSTRAP & TOST COMPARISONS (INCLUDING STRICT FULL-PROFILE MATCHING)
# ============================================================
fp_match <- res_u_5pt %>%
  inner_join(dplyr::select(res_u_full, ID, OCC, AUC_FB_Full = auc_fb_med, AUC_FB_FullMean = auc_fb_mean), by = c("ID", "OCC"))

tab_paired_tost <- bind_rows(
  boot_paired_tost(hyb_5pt$te_min,     fp_match$AUC_FB_Full,   fp_match$AUC_logdown, fp_match$ID, tibble(Comparison = "5pts Hyb_lamMin minus FullProfile FB_Med (n=143)")),
  boot_paired_tost(res_u_5pt$auc_fb_med, fp_match$AUC_FB_Full, fp_match$AUC_logdown, fp_match$ID, tibble(Comparison = "5pts FB_Med minus FullProfile FB_Med (n=143)")),
  boot_paired_tost(res_u_5pt$auc_fb_mean, res_u_5pt$auc_map,   res_u_5pt$AUC_logdown, res_u_5pt$ID, tibble(Comparison = "5pts FB_Mean minus MAP_S12")),
  boot_paired_tost(res_u_5pt$auc_fb_mean, ml_5pt$s10$te_svm,   res_u_5pt$AUC_logdown, res_u_5pt$ID, tibble(Comparison = "5pts FB_Mean minus ML_Sim10_SVM")),
  boot_paired_tost(res_u_5pt$auc_fb_mean, ml_5pt$s10$te_xgb,   res_u_5pt$AUC_logdown, res_u_5pt$ID, tibble(Comparison = "5pts FB_Mean minus ML_Sim10_XGB")),
  boot_paired_tost(res_u_5pt$auc_fb_mean, ml_5pt$real$te_svm,  res_u_5pt$AUC_logdown, res_u_5pt$ID, tibble(Comparison = "5pts FB_Mean minus ML_Real806_SVM")),
  boot_paired_tost(res_u_4pt$auc_fb_med,  res_u_4pt$auc_map,   res_u_4pt$AUC_logdown, res_u_4pt$ID, tibble(Comparison = "4pts FB_Med minus MAP_S12")),
  boot_paired_tost(res_u_4pt$auc_fb_med,  ml_4pt$s10$te_svm,   res_u_4pt$AUC_logdown, res_u_4pt$ID, tibble(Comparison = "4pts FB_Med minus ML_Sim10_SVM")),
  boot_paired_tost(res_u_4pt$auc_fb_med,  ml_4pt$s10$te_xgb,   res_u_4pt$AUC_logdown, res_u_4pt$ID, tibble(Comparison = "4pts FB_Med minus ML_Sim10_XGB")),
  boot_paired_tost(hyb_4pt$te_min,        ml_4pt$s10$te_svm,   res_u_4pt$AUC_logdown, res_u_4pt$ID, tibble(Comparison = "4pts Hyb_lamMin minus ML_Sim10_SVM"))
)
write_csv_safe(tab_paired_tost, file.path(DIR_TABLES, "TableS16_Paired_Bootstrap_and_TOST.csv"))
show_table(tab_paired_tost, "Supplementary Table S16. Paired Patient-Bootstrap Differences and TOST Equivalence")

# ============================================================
# 7.4 EMPIRICAL 180 MG DOSING DECISION SIMULATION & SUBGROUP STRATIFICATIONS
# ============================================================
dose_rule_180 <- function(auc_v, amt_v) {
  act <- ifelse(auc_v < 30, "Increase", ifelse(auc_v > 60, "Decrease", "Maintain"))
  d_prop <- round((amt_v * 45 / pmax(auc_v, 1)) / 180) * 180
  d_new <- ifelse(act == "Maintain", amt_v,
           ifelse(act == "Increase", pmin(pmax(d_prop, amt_v + 180), 1080), pmax(pmin(d_prop, amt_v - 180), 180)))
  tibble(action = act, dose_new = d_new)
}

eval_dose_sim <- function(df, pred_v, lbl, use_cri = FALSE) {
  dr <- dose_rule_180(df$AUC_logdown, df$AMT)
  dp <- dose_rule_180(pred_v, df$AMT)
  n_harm <- sum((dr$action == "Increase" & dp$action == "Decrease") | (dr$action == "Decrease" & dp$action == "Increase"))
  pct_cert <- NA_real_; acc_cert <- NA_real_; pct_cov <- NA_real_
  if (use_cri) {
    cert <- (df$cri_hi < 30) | (df$cri_lo >= 30 & df$cri_hi <= 60) | (df$cri_lo > 60)
    pct_cert <- 100 * mean(cert, na.rm = TRUE)
    acc_cert <- if (any(cert, na.rm = TRUE)) 100 * mean(dr$action[cert] == dp$action[cert], na.rm = TRUE) else NA_real_
    pct_cov  <- 100 * mean(df$AUC_logdown >= df$cri_lo & df$AUC_logdown <= df$cri_hi, na.rm = TRUE)
  }
  bind_cols(lbl, tibble(
    n_occ = nrow(df),
    Dir_Concordance_pct = round(100 * mean(dr$action == dp$action), 1),
    Harmful_Opposite_pct = round(100 * n_harm / nrow(df), 1),
    Harmful_CI95_upper = round(if (n_harm == 0) 300 / nrow(df) else 100 * prop.test(n_harm, nrow(df))$conf.int[2], 1),
    Exact_180mg_Match_pct = round(100 * mean(dr$dose_new == dp$dose_new), 1),
    CrI95_Coverage_Ref_pct = round(pct_cov, 1),
    CrI95_SingleClass_pct = round(pct_cert, 1),
    Dir_Acc_SingleClass_pct = round(acc_cert, 1)
  ))
}

tab_dose_sim <- bind_rows(
  eval_dose_sim(res_u_5pt, res_u_5pt$auc_fb_med,  tibble(Schedule = "0-2-4-6-8h", Method = "FullBayes_S12_Median"), TRUE),
  eval_dose_sim(res_u_5pt, res_u_5pt$auc_fb_mean, tibble(Schedule = "0-2-4-6-8h", Method = "FullBayes_S12_Mean"),   TRUE),
  eval_dose_sim(res_u_5pt, hyb_5pt$te_min,        tibble(Schedule = "0-2-4-6-8h", Method = "Hybrid_Destere_lamMin"), FALSE),
  eval_dose_sim(res_u_4pt, res_u_4pt$auc_fb_med,  tibble(Schedule = "0-2-4-8h",   Method = "FullBayes_S12_Median"), TRUE),
  eval_dose_sim(res_u_4pt, hyb_4pt$te_min,        tibble(Schedule = "0-2-4-8h",   Method = "Hybrid_Destere_lamMin"), FALSE),
  eval_dose_sim(res_u_6h,  res_u_6h$auc_fb_med,   tibble(Schedule = "0-2-4-6h",   Method = "FullBayes_S12_Median"), TRUE)
)
write_csv_safe(tab_dose_sim, file.path(DIR_TABLES, "TableS17_Empirical_180mg_Dosing_Simulation.csv"))
show_table(tab_dose_sim, "Supplementary Table S17. Empirical 180 mg Dose-Adjustment Simulation and 95% CrI Actionability")

# Subgroup stratifications (Age, Indication, CsA, Hub, Assay, Known Sex)
eval_subgroups <- function(df, pred_v, sc_lbl, meth_lbl) {
  d <- df %>% mutate(
    pred_use   = pred_v,
    Age_Grp    = ifelse(!is.na(AGE) & AGE < 18, "<18_yr", ">=18_yr"),
    Known_Sex  = ifelse(SEX_known, "Known_Sex", "Unknown_Sex")
  )
  vars_s <- c("Age_Grp", "IND_clean", "COT_ciclo", "Center_Hub", "ASSAY", "Known_Sex")
  map_dfr(vars_s, function(vs) {
    d %>% group_by(Modality = as.character(.data[[vs]])) %>%
      reframe({
        pe <- (pred_use - AUC_logdown) / AUC_logdown
        tibble(Schedule = sc_lbl, Method = meth_lbl, Stratum = vs, n_occ = n(),
               rMPE_pct = round(100 * mean(pe), 2), rRMSE_pct = round(100 * sqrt(mean(pe^2)), 2),
               MdAPE_pct = round(100 * median(abs(pe)), 2), out20_pct = round(100 * mean(abs(pe) > 0.20), 1))
      })
  })
}

tab_subgroups <- bind_rows(
  eval_subgroups(res_u_5pt, res_u_5pt$auc_fb_med, "0-2-4-6-8h", "FullBayes_S12_Median"),
  eval_subgroups(res_u_5pt, hyb_5pt$te_min,       "0-2-4-6-8h", "Hybrid_Destere_lamMin"),
  eval_subgroups(res_u_4pt, res_u_4pt$auc_fb_med, "0-2-4-8h",   "FullBayes_S12_Median"),
  eval_subgroups(res_u_4pt, ml_4pt$s10$te_svm,    "0-2-4-8h",   "ML_Sim10_SVM")
)
write_csv_safe(tab_subgroups, file.path(DIR_TABLES, "TableS18_Subgroup_Stratifications.csv"))

# ============================================================
# 7.5 PUBLICATION FIGURES 3 AND 4 (PURE WHITE BACKGROUND, FLAT VECTOR STYLE)
# ============================================================
# Figure 3: Benchmark comparison across key methods on 0-2-4-6-8h and 0-2-4-8h (Primary vs Complete >9h)
df_f3 <- bind_rows(
  tab3_master_prim %>%
    dplyr::filter(Schedule %in% c("0-2-4-6-8h", "0-2-4-8h"),
                  Method %in% c("01_FullBayes_S12_Median", "02_FullBayes_S12_Mean", "03_MAP_BE_S12",
                                "03b_Hybrid_Destere_lamMin_PreSpec", "03c_Hybrid_Destere_lam1se_PostHoc",
                                "08_ML_Sim10_SVM_Primary", "09_ML_Sim10_XGB", "12_ML_S12_40_XGB_Amortized",
                                "14_ML_RealTrain806_SVM")) %>%
    mutate(Target = "Hold-Out Primary Reference (C0-closed)"),
  tab_gt9h_all %>%
    dplyr::filter(Subset == "1_Pooled_gt9h",
                  Method %in% c("1_FB_S12_Median", "2_FB_S12_Mean", "3_MAP_BE_S12",
                                "4_Hyb_lamMin_OOF", "5_Hyb_lam1se_OOF",
                                "6_ML_Sim10_XGB", "7_ML_S12_40_XGB", "8_ML_Real_SVM_OOF")) %>%
    mutate(Target = "Truly Complete Profiles (>9 h, No Extrapolation)")
) %>%
  mutate(Label = case_when(
    grepl("FullBayes_S12_Median|1_FB_S12_Median", Method) ~ "Full Bayesian S12 (Median)",
    grepl("FullBayes_S12_Mean|2_FB_S12_Mean",     Method) ~ "Full Bayesian S12 (Mean)",
    grepl("MAP_BE_S12|3_MAP_BE_S12",              Method) ~ "MAP-BE S12",
    grepl("lamMin",                               Method) ~ "Hybrid Destere (lambda.min)",
    grepl("lam1se",                               Method) ~ "Hybrid Destere (lambda.1se)",
    grepl("Sim10_SVM",                            Method) ~ "Pure ML SVM-RBF (Sim 10%)",
    grepl("Sim10_XGB",                            Method) ~ "Pure ML XGBoost (Sim 10%)",
    grepl("S12_40_XGB",                           Method) ~ "ML Amortized S12 (Sim 40.6%)",
    TRUE                                                  ~ "Pure ML SVM-RBF (Real Train)"
  ))

p_fig3 <- ggplot(df_f3, aes(x = reorder(Label, -rRMSE_pct), y = rRMSE_pct, fill = Target)) +
  geom_hline(yintercept = 20, linetype = "dashed", color = "#CB181D", linewidth = 0.6) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68, alpha = 0.9) +
  coord_flip() +
  facet_wrap(~ Schedule, ncol = 1) +
  scale_fill_manual(values = c("Hold-Out Primary Reference (C0-closed)" = "#2171B5",
                               "Truly Complete Profiles (>9 h, No Extrapolation)" = "#238B45")) +
  labs(title = "Benchmark of MIPD Paradigms: Primary Hold-Out vs Truly Complete Profiles (> 9 h)",
       x = NULL, y = "Relative RMSE (%)", fill = NULL) +
  theme_pub +
  theme(legend.position = "top")

if (isTRUE(getOption("mipd.show_plots", FALSE))) print(p_fig3)   # display only (figures are saved below)
ggsave_safe(file.path(DIR_FIGURES, "Figure3_Benchmark_Primary_vs_CompleteProfiles.png"), p_fig3, width = 9.5, height = 7.2, dpi = 300, bg = "white")
ggsave_safe(file.path(DIR_FIGURES, "Figure3_Benchmark_Primary_vs_CompleteProfiles.pdf"), p_fig3, width = 9.5, height = 7.2, bg = "white")

# Figure 4: Predicted vs Reference AUC and Relative Bland-Altman on 0-2-4-6-8h (n = 143)
df_f4 <- tibble(
  Ref = res_u_5pt$AUC_logdown,
  `Full Bayesian S12 (Mean)`    = res_u_5pt$auc_fb_mean,
  `Hybrid Destere (lambda.min)` = hyb_5pt$te_min,
  `ML Amortized S12 (40.6%)`    = ml_5pt$s1240$te_xgb,
  `Pure ML SVM-RBF (Sim 10%)`   = ml_5pt$s10$te_svm
) %>%
  pivot_longer(-Ref, names_to = "Method", values_to = "Pred") %>%
  mutate(Method = factor(Method, levels = c("Full Bayesian S12 (Mean)", "Hybrid Destere (lambda.min)",
                                            "ML Amortized S12 (40.6%)", "Pure ML SVM-RBF (Sim 10%)")),
         RelErr_pct = 100 * (Pred - Ref) / Ref,
         Mean_AUC   = 0.5 * (Pred + Ref))

p_f4_sc <- ggplot(df_f4, aes(x = Ref, y = Pred)) +
  geom_abline(slope = 1, intercept = 0, color = "black", linewidth = 0.6) +
  geom_abline(slope = c(0.8, 1.2), intercept = 0, linetype = "dotted", color = "grey45") +
  geom_point(alpha = 0.55, size = 1.4, color = "#08519C") +
  facet_wrap(~ Method, nrow = 1) +
  coord_cartesian(xlim = c(0, 140), ylim = c(0, 140)) +
  labs(title = "A. Predicted vs Reference MPA AUC0-12h (0-2-4-6-8h, n = 143)",
       x = "Reference NCA AUC0-12h (mg.h/L)", y = "Predicted AUC0-12h (mg.h/L)") +
  theme_pub

ba_s4 <- df_f4 %>% group_by(Method) %>%
  summarise(m = mean(RelErr_pct), lo = m - 1.96 * sd(RelErr_pct), hi = m + 1.96 * sd(RelErr_pct), .groups = "drop")

p_f4_ba <- ggplot(df_f4, aes(x = Mean_AUC, y = RelErr_pct)) +
  geom_hline(yintercept = c(-20, 20), linetype = "dotted", color = "grey50") +
  geom_hline(data = ba_s4, aes(yintercept = m),  color = "#08519C", linewidth = 0.7) +
  geom_hline(data = ba_s4, aes(yintercept = lo), color = "#CB181D", linetype = "dashed") +
  geom_hline(data = ba_s4, aes(yintercept = hi), color = "#CB181D", linetype = "dashed") +
  geom_point(alpha = 0.55, size = 1.4, color = "#252525") +
  facet_wrap(~ Method, nrow = 1) +
  coord_cartesian(ylim = c(-65, 65)) +
  labs(title = "B. Relative Bland-Altman Agreement (0-2-4-6-8h, n = 143)",
       x = "Mean of Predicted and Reference AUC0-12h (mg.h/L)", y = "Relative Error (%)") +
  theme_pub

fig4 <- p_f4_sc / p_f4_ba
if (isTRUE(getOption("mipd.show_plots", FALSE))) print(fig4)   # display only (figures are saved below)
ggsave_safe(file.path(DIR_FIGURES, "Figure4_Agreement_and_BlandAltman_5pts.png"), fig4, width = 11.5, height = 6.8, dpi = 300, bg = "white")
ggsave_safe(file.path(DIR_FIGURES, "Figure4_Agreement_and_BlandAltman_5pts.pdf"), fig4, width = 11.5, height = 6.8, bg = "white")

save_obj(tab3_master_prim, tab3_master_noc0, tab4_master_cls, tab_master_cal, tab_gt9h_all,
         tab_paired_tost, tab_dose_sim, tab_subgroups, fp_match)
# =============================================================================
# Additional paired comparisons reported in the manuscript (Table 4)
# Source: Audit_Claude.Rmd, block R-08 (verbatim), plus the hybrid-vs-FB and
# 0-2-4-6 h FB-vs-MAP comparisons computed with the same function.
# =============================================================================
tst <- function(p1, p2, df, lbl, ...) boot_paired_tost(p1, p2, df$AUC_logdown, df$ID, tibble(Comparison = lbl), ...)
tab_tost_add <- dplyr::bind_rows(
  tst(res_u_5pt$auc_fb_med, res_u_5pt$auc_map,   res_u_5pt, "5pts FB_Med - MAP_S12"),
  tst(res_u_5pt$auc_fb_med, ml_5pt$s10$te_svm,   res_u_5pt, "5pts FB_Med - ML_Sim10_SVM"),
  tst(res_u_5pt$auc_fb_med, ml_5pt$s10$te_xgb,   res_u_5pt, "5pts FB_Med - ML_Sim10_XGB"),
  tst(res_u_5pt$auc_fb_med, ml_5pt$s1240$te_xgb, res_u_5pt, "5pts FB_Med - ML_Amorti_S12"),
  tst(res_u_5pt$auc_fb_med, ml_5pt$real$te_svm,  res_u_5pt, "5pts FB_Med - ML_Reel_SVM"),
  tst(res_u_4pt$auc_fb_med, ml_4pt$s1240$te_xgb, res_u_4pt, "4pts FB_Med - ML_Amorti_S12"),
  tst(res_u_4pt$auc_fb_med, ml_4pt$real$te_svm,  res_u_4pt, "4pts FB_Med - ML_Reel_SVM"))
tab_marges <- purrr::map_dfr(c(1.5, 2.5, 3.5), function(m)
  tst(res_u_5pt$auc_fb_med, ml_5pt$s10$te_xgb, res_u_5pt,
      paste0("5pts FB_Med - ML_Sim10_XGB, marge ", m), eq_r = m, eq_o = 2 * m))
# Added for the manuscript (same function and seed)
tab_tost_extra <- dplyr::bind_rows(
  tst(hyb_5pt$te_min,       res_u_5pt$auc_fb_med, res_u_5pt, "5pts Hyb_lamMin - FB_Med"),
  tst(hyb_4pt$te_min,       res_u_4pt$auc_fb_med, res_u_4pt, "4pts Hyb_lamMin - FB_Med"),
  tst(res_u_6h$auc_fb_med,  res_u_6h$auc_map,     res_u_6h,  "6h FB_Med - MAP_S12"),
  tst(res_u_4pt$auc_fb_med, ml_4pt$s10$te_svm,    res_u_4pt, "4pts FB_Med - ML_Sim10_SVM"),
  tst(res_u_4pt$auc_fb_med, ml_4pt$s10$te_xgb,    res_u_4pt, "4pts FB_Med - ML_Sim10_XGB"),
  tst(res_u_4pt$auc_fb_med, res_u_4pt$auc_map,    res_u_4pt, "4pts FB_Med - MAP_S12"))
print(tab_tost_add, width = Inf)
print(tab_marges, width = Inf)
print(tab_tost_extra, width = Inf)
write_csv_safe(tab_tost_add,   file.path(DIR_TABLES, "Table4_Paired_TOST_FB_Median.csv"))
write_csv_safe(tab_marges,     file.path(DIR_TABLES, "Table4b_TOST_Margin_Sensitivity.csv"))
write_csv_safe(tab_tost_extra, file.path(DIR_TABLES, "Table4c_Paired_Additional_Comparisons.csv"))
save_obj(tab_tost_add, tab_marges, tab_tost_extra)

stop_log(log_con)
