# =============================================================================
# 09_bayesian_estimation - MAP-BE and full Bayesian estimation (S12) and published MAP-BE comparators
# -----------------------------------------------------------------------------
# Runs the unified S12 engine (MAP-BE + full Bayesian: 12,000 importance draws with
# 4-chain MCMC fallback) and the three published models on the held-out cohort,
# then the S12 engine on the development cohort (inputs of the hybrid models).
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 4 and section 5, lines 1478-1485).
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("09_bayesian_estimation")
load_obj("res_tr", "res_te", "obs_tr_by", "obs_te_by")
sp_s12  <- load_s12_spec(F_S12_POP)
n_r_s12 <- length(sp_s12$idx_R)

Tp_2026 <- make_T_pool(2026L, n_r_s12)
Tp_2027 <- make_T_pool(2027L, n_r_s12)
Tp_2028 <- make_T_pool(2028L, n_r_s12)

cl <- makeCluster(N_CORES)
clusterEvalQ(cl, { suppressPackageStartupMessages({ library(kernlab); library(xgboost) }) })
# (notebook line "on.exit(stopCluster(cl))" removed: under source() it would close the cluster immediately;
#  the cluster is stopped explicitly at the end of this script)

clusterExport(cl, varlist = c(
  "sp_s12", "Tp_2026", "Tp_2027", "Tp_2028", "SIGMA_LOG_WINTER",
  "cc_s12_exact_mat", "cc_s12_exact_vec", "w_quantile", "make_obj_s12_exact",
  "laplace_cov_from_obj", "calc_split_rhat", "calc_ess_mcmc", "integrate_0_8_mat",
  "run_mcmc_4chains_hybrid", "fit_fb_unified",
  "cc_2cpt_ss", "fit_map_winter", "fit_map_chen", "integrale_gamma_scalar", "fit_map_fromage"
), envir = environment())

# Extract & run key clinical schedules on Hold-Out
ex_te_full  <- extract_lss_tasks(res_te, obs_te_by, NULL)
ex_te_5pt   <- extract_lss_tasks(res_te, obs_te_by, c(0, 2, 4, 6, 8))
ex_te_4pt   <- extract_lss_tasks(res_te, obs_te_by, c(0, 2, 4, 8))
ex_te_6h    <- extract_lss_tasks(res_te, obs_te_by, c(0, 2, 4, 6))
ex_te_5p6h  <- extract_lss_tasks(res_te, obs_te_by, c(0, 1, 2, 4, 6))
ex_te_1248  <- extract_lss_tasks(res_te, obs_te_by, c(1, 2, 4, 8))
ex_te_248   <- extract_lss_tasks(res_te, obs_te_by, c(2, 4, 8))
ex_te_5nom  <- extract_lss_tasks(res_te, obs_te_by, c(0, 2, 4, 6, 8), use_nominal = TRUE)
ex_te_4nom  <- extract_lss_tasks(res_te, obs_te_by, c(0, 2, 4, 8),    use_nominal = TRUE)

message("Running unified S12 Bayesian engine (Laplace 12k + 4-chain hybrid MCMC fallback) on Hold-Out...")
res_u_full <- run_unified_s12(ex_te_full, calc_auc08 = TRUE,  want_ec = FALSE, run_pub_map = FALSE)
res_u_5pt  <- run_unified_s12(ex_te_5pt,  calc_auc08 = TRUE,  want_ec = TRUE,  run_pub_map = TRUE)
res_u_4pt  <- run_unified_s12(ex_te_4pt,  calc_auc08 = TRUE,  want_ec = TRUE,  run_pub_map = TRUE)
res_u_6h   <- run_unified_s12(ex_te_6h,   calc_auc08 = TRUE,  want_ec = FALSE, run_pub_map = TRUE)
res_u_5p6h <- run_unified_s12(ex_te_5p6h, calc_auc08 = FALSE, want_ec = FALSE, run_pub_map = FALSE)
res_u_1248 <- run_unified_s12(ex_te_1248, calc_auc08 = TRUE,  want_ec = FALSE, run_pub_map = TRUE)
res_u_248  <- run_unified_s12(ex_te_248,  calc_auc08 = TRUE,  want_ec = FALSE, run_pub_map = TRUE)
res_u_5nom <- run_unified_s12(ex_te_5nom, calc_auc08 = FALSE, want_ec = FALSE, run_pub_map = FALSE)
res_u_4nom <- run_unified_s12(ex_te_4nom, calc_auc08 = FALSE, want_ec = FALSE, run_pub_map = FALSE)

# 3-seed Monte Carlo stability check on 0-2-4-6-8h
tks5_chk <- ex_te_5pt$tasks
clusterExport(cl, varlist = c("tks5_chk"), envir = environment())
seed3_chk <- bind_rows(parLapply(cl, seq_along(tks5_chk), function(i) {
  tk <- tks5_chk[[i]]
  r1 <- fit_fb_unified(tk$t, tk$y, tk$c, tk$lm, tk$amt, sp_s12, Tp_2026, ess_thresh = 100, seed_mc = 2026L + i)
  r2 <- fit_fb_unified(tk$t, tk$y, tk$c, tk$lm, tk$amt, sp_s12, Tp_2027, ess_thresh = 100, seed_mc = 3026L + i)
  r3 <- fit_fb_unified(tk$t, tk$y, tk$c, tk$lm, tk$amt, sp_s12, Tp_2028, ess_thresh = 100, seed_mc = 4026L + i)
  data.frame(ID = tk$ID, OCC = tk$OCC, a1 = r1[["auc_fb_med"]], a2 = r2[["auc_fb_med"]], a3 = r3[["auc_fb_med"]])
}))

# Diagnostics: ESS, MCMC R-hat, 3-seed stability, CL/F shrinkage, AUC0-8h CI, and exact vs nominal timing
s12_list_diag <- list(
  "Full_Profile" = res_u_full, "0-2-4-6-8h" = res_u_5pt, "0-2-4-8h" = res_u_4pt,
  "0-2-4-6h" = res_u_6h, "0-1-2-4-6h" = res_u_5p6h, "1-2-4-8h" = res_u_1248, "2-4-8h" = res_u_248
)

tab_mcmc_diag <- map_dfr(s12_list_diag, function(df) {
  mc <- df %>% dplyr::filter(used_mcmc == 1)
  tibble(
    n_occ = nrow(df), n_MCMC_fallback = nrow(mc), pct_MCMC = round(100 * mean(df$used_mcmc == 1), 1),
    ESS_min = round(min(df$ess), 1), ESS_median = round(median(df$ess), 1),
    MCMC_Rhat_max = if (nrow(mc) > 0) round(max(mc$rhat, na.rm = TRUE), 4) else NA_real_,
    MCMC_pct_Rhat_lt105 = if (nrow(mc) > 0) round(100 * mean(mc$rhat < 1.05, na.rm = TRUE), 1) else NA_real_,
    MCMC_acc_mean_pct = if (nrow(mc) > 0) round(100 * mean(mc$acc_rate, na.rm = TRUE), 1) else NA_real_
  )
}, .id = "Schedule")

tab_mc3_stab <- seed3_chk %>%
  mutate(d12 = 100 * abs(a2 - a1) / a1, d13 = 100 * abs(a3 - a1) / a1) %>%
  summarise(Schedule = "0-2-4-6-8h (3 independent seeds)", n_occ = n(),
            Med_rel_diff_pct = round(median(c(d12, d13)), 3),
            P95_rel_diff_pct = round(quantile(c(d12, d13), 0.95), 3),
            Max_rel_diff_pct = round(max(c(d12, d13)), 3))

var_cl_prior <- 1 / sp_s12$Sig_inv[1, 1]
tab_shrinkage <- map_dfr(s12_list_diag, function(df) {
  eta_fb_mean <- df$eta_cl_fb + log(df$auc_fb_med / df$auc_fb_mean)
  tibble(
    n_occ = nrow(df),
    Shrink_MAP_CL_pct     = round(100 * (1 - var(df$eta_cl_map) / var_cl_prior), 1),
    Shrink_FB_Med_CL_pct  = round(100 * (1 - var(df$eta_cl_fb)  / var_cl_prior), 1),
    Shrink_FB_Mean_CL_pct = round(100 * (1 - var(eta_fb_mean)   / var_cl_prior), 1)
  )
}, .id = "Schedule")

tab_auc08_fb_vs_map <- map_dfr(s12_list_diag[c("Full_Profile", "0-2-4-6-8h", "0-2-4-8h", "0-2-4-6h", "1-2-4-8h", "2-4-8h")], function(df) {
  d <- df %>% dplyr::filter(!is.na(AUC_0_8_obs))
  r_fb  <- calc_reg_boot(d$auc08_fb,  d$AUC_0_8_obs, d$ID, tibble(Est = "FB"))
  r_map <- calc_reg_boot(d$auc08_map, d$AUC_0_8_obs, d$ID, tibble(Est = "MAP"))
  dp    <- boot_paired_tost(d$auc08_fb, d$auc08_map, d$AUC_0_8_obs, d$ID, tibble(Pair = "FB minus MAP"))
  tibble(
    n_occ = r_fb$n_occ, n_pat = r_fb$n_pat,
    FB_rRMSE = r_fb$rRMSE_pct, MAP_rRMSE = r_map$rRMSE_pct,
    Diff_rRMSE_IC95 = dp$Diff_rRMSE_IC95,
    FB_out20 = r_fb$out20_pct, MAP_out20 = r_map$out20_pct,
    Diff_out20_IC95 = dp$Diff_out20_IC95
  )
}, .id = "Schedule")

tab_time_sens <- bind_rows(
  calc_reg_boot(res_u_5pt$auc_fb_med, res_u_5pt$AUC_logdown, res_u_5pt$ID, tibble(Schedule = "0-2-4-6-8h", Timing = "Exact_Recorded")),
  calc_reg_boot(res_u_5nom$auc_fb_med, res_u_5nom$AUC_logdown, res_u_5nom$ID, tibble(Schedule = "0-2-4-6-8h", Timing = "Nominal_Grid")),
  calc_reg_boot(res_u_4pt$auc_fb_med, res_u_4pt$AUC_logdown, res_u_4pt$ID, tibble(Schedule = "0-2-4-8h", Timing = "Exact_Recorded")),
  calc_reg_boot(res_u_4nom$auc_fb_med, res_u_4nom$AUC_logdown, res_u_4nom$ID, tibble(Schedule = "0-2-4-8h", Timing = "Nominal_Grid"))
) %>%
  mutate(Pct_dev_gt5min = c(round(100 * mean(ex_te_5pt$dev_min > 5), 1), NA,
                            round(100 * mean(ex_te_4pt$dev_min > 5), 1), NA))

write_csv_safe(tab_mcmc_diag,       file.path(DIR_TABLES, "TableS4_FullBayes_ESS_MCMC_Rhat.csv"))
write_csv_safe(tab_mc3_stab,        file.path(DIR_TABLES, "TableS4b_FullBayes_3Seed_Stability.csv"))
write_csv_safe(tab_shrinkage,       file.path(DIR_TABLES, "TableS5_CL_Shrinkage_by_Schedule.csv"))
write_csv_safe(tab_auc08_fb_vs_map, file.path(DIR_TABLES, "TableS6_Observed_AUC08_FB_vs_MAP.csv"))
write_csv_safe(tab_time_sens,       file.path(DIR_TABLES, "TableS7_Exact_vs_Nominal_Timing.csv"))

show_table(tab_mcmc_diag,       "Supplementary Table S4. Full Bayesian Sampler Diagnostics (Laplace 12k + 4-Chain Hybrid MCMC)")
show_table(tab_mc3_stab,        "Supplementary Table S4b. Monte Carlo Stability Across Three Independent Seeds")
show_table(tab_auc08_fb_vs_map, "Supplementary Table S6. Paired Full Bayesian vs MAP-BE on Observed Non-Extrapolated AUC0-8h")

# Run the exact same unified S12 engine on Training cohort (0-2-4-6-8h and 0-2-4-8h)
message("Running unified S12 Bayesian engine on Training cohort for Hybrid Destere models...")
ex_tr_5pt <- extract_lss_tasks(res_tr, obs_tr_by, c(0, 2, 4, 6, 8))
ex_tr_4pt <- extract_lss_tasks(res_tr, obs_tr_by, c(0, 2, 4, 8))
ex_tr_6h  <- extract_lss_tasks(res_tr, obs_tr_by, c(0, 2, 4, 6))

res_u_tr5 <- run_unified_s12(ex_tr_5pt, calc_auc08 = FALSE, want_ec = TRUE,  run_pub_map = FALSE)
res_u_tr4 <- run_unified_s12(ex_tr_4pt, calc_auc08 = FALSE, want_ec = TRUE,  run_pub_map = FALSE)

save_obj(res_u_full, res_u_5pt, res_u_4pt, res_u_6h, res_u_5p6h, res_u_1248, res_u_248,
         res_u_5nom, res_u_4nom, seed3_chk, s12_list_diag,
         ex_te_full, ex_te_5pt, ex_te_4pt, ex_te_6h, ex_tr_5pt, ex_tr_4pt, ex_tr_6h,
         res_u_tr5, res_u_tr4, tab_mcmc_diag, tab_mc3_stab, tab_shrinkage, tab_auc08_fb_vs_map, tab_time_sens)
try(stopCluster(cl), silent = TRUE)

stop_log(log_con)
