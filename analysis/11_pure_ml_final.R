# =============================================================================
# 11_pure_ml_final - Pure machine learning, ablations, MLR baseline and binary classifiers
# -----------------------------------------------------------------------------
# Builds (or reloads) the 6,000-profile multi-model simulation pool, then fits the
# simulation-trained, S12-only, leave-S12-out and real-data ML models, the MLR baseline,
# the dedicated binary classifiers and the 10-repetition variability audit.
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 6, lines 1574-2005).
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("11_pure_ml_final")
load_obj("res_tr", "res_te", "obs_te_by", "res_u_tr5", "res_u_tr4", "res_u_5pt", "res_u_4pt", "res_u_6h",
         "ex_tr_5pt", "ex_tr_4pt", "ex_tr_6h", "ex_te_5pt", "ex_te_4pt", "ex_te_6h")
sp_s12  <- load_s12_spec(F_S12_POP)
n_r_s12 <- length(sp_s12$idx_R)
if (!isTRUE(REGENERATE_SIMULATIONS) && (!file.exists(F_SIM_CLEAN_CACHE) || !file.exists(F_SIM_NOISY_CACHE))) {
  stop("REGENERATE_SIMULATIONS = FALSE but the cached simulation files were not found.", call. = FALSE)
}
# The original notebook regenerated the pool whenever mrgsolve was installed.
if (isTRUE(REGENERATE_SIMULATIONS) && !requireNamespace("mrgsolve", quietly = TRUE)) {
  stop("REGENERATE_SIMULATIONS = TRUE requires the package mrgsolve.", call. = FALSE)
}

# 6.1 Multi-model simulation pool (seeds 20261-20265, as in the notebook)
if (isTRUE(REGENERATE_SIMULATIONS)) {
  message("Generating 6,000 multi-model virtual profiles (using exact S12 tail formula)...")
  suppressPackageStartupMessages(library(mrgsolve))
  n_pm   <- 1500L
  t_grid <- c(0, 0.3, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
  t_fine <- sort(unique(round(c(seq(0, 12, by = 0.05), 0.3), 4)))
  idx_gf <- match(round(t_grid, 4), round(t_fine, 4))
  d_vals <- c(180, 360, 540, 720, 1080)
  d_prob <- c(0.12, 0.39, 0.19, 0.25, 0.05)

  auc_ld_vec <- function(tv, cv) {
    dt <- diff(tv); c1 <- cv[-length(cv)]; c2 <- cv[-1]
    sl <- 0.5 * dt * (c1 + c2)
    sum(ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), sl))
  }

  # Model 1: de Winter et al. (2008)
  mod_w <- mcode("sim_winter_pub", "
$PARAM
TVCL = 16, TVVC = 40, TVVP = 518, TVQ = 22, TVKA = 3,
TVALAG1 = 0.95, TVALAG2 = 1.88, TVALAG3 = 4.83, POP_MIX = 1

$CMT GUT CENT PERI

$OMEGA
0.1521
0.693
0.475
3.219
1.5
0.16

$MAIN
double CL = TVCL * exp(ETA(1));
double VC = TVVC * exp(ETA(2));
double Q  = TVQ  * exp(ETA(3));
double VP = TVVP * exp(ETA(4));
double KA = TVKA * exp(ETA(5));
double AB = (POP_MIX == 2) ? TVALAG2 : ((POP_MIX == 3) ? TVALAG3 : TVALAG1);
double AR = AB * exp(ETA(6));
int BAD   = (AR >= 11.8) ? 1 : 0;
ALAG_GUT  = (AR >= 11.8) ? 11.8 : AR;

$ODE
dxdt_GUT  = -KA * GUT;
dxdt_CENT = KA * GUT - (CL / VC) * CENT - Q * (CENT / VC - PERI / VP);
dxdt_PERI = Q * (CENT / VC - PERI / VP);

$TABLE
double CP = CENT / VC;

$CAPTURE CP CL BAD
", quiet = TRUE)

  set.seed(20261)
  ev_w <- tibble(ID = seq_len(n_pm), time = 0, cmt = 1, evid = 1, ii = 12, ss = 1,
                 amt = sample(d_vals, n_pm, TRUE, d_prob), POP_MIX = sample(1:3, n_pm, TRUE, c(0.51, 0.32, 0.17)))
  sw <- mod_w %>% data_set(ev_w) %>% mrgsim(end = -1, add = t_fine, obsonly = TRUE, maxsteps = 50000) %>%
    as_tibble() %>% mutate(tr = round(time, 4))
  w_auc <- sw %>% group_by(ID) %>%
    summarise(CL = first(CL), BAD = max(BAD), bad_cp = any(!is.finite(CP) | CP < 0),
              AUC_ref = if (!any(!is.finite(CP) | CP < 0)) auc_ld_vec(tr, CP) else NA_real_, .groups = "drop") %>%
    left_join(dplyr::select(ev_w, ID, AMT = amt), by = "ID") %>%
    mutate(qc_fail = BAD == 1 | bad_cp | !is.finite(AUC_ref) | abs(AUC_ref - AMT / CL) / (AMT / CL) > 0.05)
  w_df <- sw %>% dplyr::filter(tr %in% round(t_grid, 4)) %>% mutate(tc = paste0("C", tr)) %>%
    dplyr::select(ID, tc, CP) %>% pivot_wider(names_from = tc, values_from = CP) %>%
    left_join(w_auc, by = "ID") %>% mutate(source_model = "Winter_2008")

  # Model 2: Chen et al. (2018, Table 4)
  mod_c <- mcode("sim_chen_pub", "
$PARAM
TVCL = 9.7, TVVC = 30.8, TVQ = 24.0, TVVP = 682,
TVKA = 0.80, TVALAG = 0.88, THETA_CNI = 0.33, CICLO = 1

$CMT GUT CENT PERI

$OMEGA
0.17331
0.62321
0.35791
1.25173
0.42241
0.04601

$MAIN
double CL = TVCL * exp(THETA_CNI * CICLO) * exp(ETA(1));
double VC = TVVC * exp(ETA(2));
double Q  = TVQ  * exp(ETA(3));
double VP = TVVP * exp(ETA(4));
double KA = TVKA * exp(ETA(5));
double AR = TVALAG * exp(ETA(6));
int BAD   = (AR >= 11.8) ? 1 : 0;
ALAG_GUT  = (AR >= 11.8) ? 11.8 : AR;

$ODE
dxdt_GUT  = -KA * GUT;
dxdt_CENT = KA * GUT - (CL / VC) * CENT - Q * (CENT / VC - PERI / VP);
dxdt_PERI = Q * (CENT / VC - PERI / VP);

$TABLE
double CP = CENT / VC;

$CAPTURE CP CL BAD
", quiet = TRUE)

  set.seed(20262)
  am_c <- sample(d_vals, n_pm, TRUE, d_prob)
  ev_c <- tibble(ID = seq_len(n_pm), time = 0, cmt = 1, evid = 1, ii = 12, ss = 1,
                 AMT_ECMPS = am_c, amt = 0.936 * am_c, CICLO = rbinom(n_pm, 1, 49 / 65))
  sc <- mod_c %>% data_set(ev_c) %>% mrgsim(end = -1, add = t_fine, obsonly = TRUE, maxsteps = 50000) %>%
    as_tibble() %>% mutate(tr = round(time, 4))
  c_auc <- sc %>% group_by(ID) %>%
    summarise(CL = first(CL), BAD = max(BAD), bad_cp = any(!is.finite(CP) | CP < 0),
              AUC_ref = if (!any(!is.finite(CP) | CP < 0)) auc_ld_vec(tr, CP) else NA_real_, .groups = "drop") %>%
    left_join(dplyr::select(ev_c, ID, AMT = AMT_ECMPS, amt_m = amt), by = "ID") %>%
    mutate(qc_fail = BAD == 1 | bad_cp | !is.finite(AUC_ref) | abs(AUC_ref - amt_m / CL) / (amt_m / CL) > 0.05)
  c_df <- sc %>% dplyr::filter(tr %in% round(t_grid, 4)) %>% mutate(tc = paste0("C", tr)) %>%
    dplyr::select(ID, tc, CP) %>% pivot_wider(names_from = tc, values_from = CP) %>%
    left_join(c_auc, by = "ID") %>% mutate(source_model = "Chen_2018")

  # Model 3: Fromage et al. (2024, Table 2)
  set.seed(20263)
  ind_f <- sample(c("RF", "CPM", "MAI"), n_pm, TRUE, c(77, 23, 12) / 112)
  pf <- tibble(ID = seq_len(n_pm), AMT = sample(d_vals, n_pm, TRUE, d_prob),
               C0 = 2.21 * exp(rnorm(n_pm, 0, 0.49)), a1 = 1280.97,
               b1 = 418.42 * exp(rnorm(n_pm, 0, sqrt(0.92^2 + 1.08^2))), a2 = 395.34,
               b2 = 95.69 * exp(case_when(ind_f == "CPM" ~ 0.59, ind_f == "MAI" ~ -0.17, TRUE ~ 0) + rnorm(n_pm, 0, 0.52)),
               FAIV = 7.87 * exp(rnorm(n_pm, 0, 0.12)), alpha = 1.81 * exp(rnorm(n_pm, 0, 0.44)))
  Cf <- matrix(NA_real_, n_pm, length(t_fine))
  d1 <- pf$b1 - pf$alpha; d2 <- pf$b2 - pf$alpha; ok1 <- d1 > 0.5; ok2 <- d2 > 0.5
  for (j in seq_along(t_fine)) {
    tj <- t_fine[j]
    if (tj <= 0) {
      Cf[, j] <- pf$C0
    } else {
      p1 <- rep(NA_real_, n_pm); p2 <- rep(NA_real_, n_pm)
      p1[ok1] <- exp(pgamma(d1[ok1] * tj, pf$a1[ok1], 1, log.p = TRUE) + pf$a1[ok1] * log(pf$b1[ok1] / d1[ok1]) - pf$alpha[ok1] * tj)
      p2[ok2] <- exp(pgamma(d2[ok2] * tj, pf$a2[ok2], 1, log.p = TRUE) + pf$a2[ok2] * log(pf$b2[ok2] / d2[ok2]) - pf$alpha[ok2] * tj)
      Cf[, j] <- pf$C0 + (pf$FAIV * pf$AMT / 100) * (0.79 * p1 + 0.21 * p2)
    }
  }
  auc_f <- apply(Cf, 1, function(cv) if (any(!is.finite(cv) | cv < 0)) NA_real_ else auc_ld_vec(t_fine, cv))
  Cg_f <- Cf[, idx_gf, drop = FALSE]; colnames(Cg_f) <- paste0("C", round(t_grid, 4))
  f_df <- bind_cols(tibble(ID = pf$ID, AMT = pf$AMT, source_model = "Fromage_2024", AUC_ref = auc_f,
                           qc_fail = !ok1 | !ok2 | !is.finite(auc_f) | auc_f <= 0), as_tibble(Cg_f))

  # Model 4: S12 (exact analytical steady-state formula cc_s12_exact_mat)
  set.seed(20264)
  cov_s <- res_tr[sample.int(nrow(res_tr), n_pm, TRUE), ]
  am_s  <- sample(d_vals, n_pm, TRUE, d_prob)
  lp_s  <- t(vapply(seq_len(n_pm), function(k) get_lm_s12(cov_s[k, ], sp_s12), numeric(8)))
  eta_s <- pmax(pmin(matrix(rnorm(n_pm * n_r_s12), n_pm, n_r_s12) %*% sp_s12$L_sig, 5.5), -5.5)
  lp_s[, sp_s12$idx_R] <- lp_s[, sp_s12$idx_R] + eta_s
  pm_s  <- exp(lp_s)
  Cs <- matrix(NA_real_, n_pm, length(t_fine))
  for (j in seq_along(t_fine)) Cs[, j] <- cc_s12_exact_mat(t_fine[j], pm_s, am_s, sp_s12$db1_fix, tau = 12)
  auc_s  <- apply(Cs, 1, function(cv) if (any(!is.finite(cv) | cv < 0)) NA_real_ else auc_ld_vec(t_fine, cv))
  auc_sx <- am_s / pm_s[, 1]
  Cg_s <- Cs[, idx_gf, drop = FALSE]; colnames(Cg_s) <- paste0("C", round(t_grid, 4))
  s_df <- bind_cols(tibble(ID = seq_len(n_pm), AMT = am_s, source_model = "S12_2026", AUC_ref = auc_s,
                           qc_fail = !is.finite(auc_s) | auc_s <= 0 | abs(auc_s - auc_sx) / auc_sx > 0.05), as_tibble(Cg_s))

  c_cols_g <- paste0("C", round(t_grid, 4))
  k_cols   <- c("source_model", "ID", "AMT", "AUC_ref", "qc_fail", c_cols_g)
  sim_noiseless <- bind_rows(dplyr::select(w_df, all_of(k_cols)), dplyr::select(c_df, all_of(k_cols)),
                             dplyr::select(f_df, all_of(k_cols)), dplyr::select(s_df, all_of(k_cols))) %>%
    group_by(source_model) %>%
    mutate(q01 = quantile(AUC_ref[!qc_fail], 0.01, na.rm = TRUE),
           q99 = quantile(AUC_ref[!qc_fail], 0.99, na.rm = TRUE)) %>%
    ungroup() %>%
    dplyr::filter(!qc_fail, AUC_ref >= q01, AUC_ref <= q99) %>%
    mutate(sim_id = paste0(source_model, "_", sprintf("%04d", ID))) %>%
    dplyr::select(sim_id, source_model, AMT, AUC_ref, all_of(c_cols_g))

  set.seed(20265)
  Cm   <- as.matrix(sim_noiseless[, c_cols_g])
  Cn10 <- Cm * exp(matrix(rnorm(length(Cm), 0, 0.10), nrow = nrow(Cm)))
  Cn10 <- ifelse(Cn10 < 0.5, 0.25, Cn10)
  colnames(Cn10) <- c_cols_g
  sim_noisy10 <- bind_cols(dplyr::select(sim_noiseless, sim_id, source_model, AMT, AUC_ref), as_tibble(Cn10))

  saveRDS_safe(sim_noiseless, file.path(DIR_SIM_OUT, "S1_sim_exact_noiseless.rds"))
  saveRDS_safe(sim_noisy10,   file.path(DIR_SIM_OUT, "S1_sim_exact_noisy10_LOQ.rds"))
} else {
  sim_noiseless <- readRDS(F_SIM_CLEAN_CACHE)
  sim_noisy10   <- readRDS(F_SIM_NOISY_CACHE)
}

set.seed(MASTER_SEED)
c_cols_sim  <- grep("^C[0-9]", names(sim_noiseless), value = TRUE)
sim_noisy40 <- sim_noiseless
for (cc in c_cols_sim) {
  v <- sim_noisy40[[cc]] * exp(rnorm(nrow(sim_noisy40), 0, sp_s12$a_err))
  sim_noisy40[[cc]] <- ifelse(v < 0.5, 0.25, v)
}

F_LSS_USE <- if (isTRUE(USE_FROZEN_ARTEFACTS)) F_FROZEN_LSS_RDS else file.path(DIR_DEV, "ml", "step3_LSS_optimisation", "S3_frozen_LSS_objects.rds")
if (file.exists(F_LSS_USE)) {
  frz_s3      <- readRDS(F_LSS_USE)
  hp_0248_svm <- frz_s3$hp_frozen_map[["SVM_RBF__0-2-4-8h"]]$hp
  hp_0248_xgb <- frz_s3$hp_frozen_map[["Reg_XGBoost__0-2-4-8h"]]$hp
  hp_038_svm  <- frz_s3$hp_frozen_map[["SVM_RBF__0-3-8h"]]$hp
  lss15_vec   <- frz_s3$frozen_table %>% dplyr::filter(Algorithme == "SVM_RBF") %>%
    arrange(desc(n_pts), Rang_CV10) %>% pull(LSS)
} else {
  warning("Frozen LSS object not found: using the hyperparameter values hard-coded in the original notebook.")
  hp_0248_svm <- list(cost_v = 3.0, sigma_v = 0.4 / 24, eps_v = 0.05)
  hp_0248_xgb <- list(max_depth = 5L, min_child = 10, eta = 0.03, nrounds = 371L)
  hp_038_svm  <- list(cost_v = 3.0, sigma_v = 0.4 / 16, eps_v = 0.05)
  lss15_vec   <- c("1-2-4-8h", "1-3-6-8h", "0-2-4-8h", "1-3-4-8h", "1-2-4-6h",
                   "1-3-8h", "2-4-8h", "1-4-8h", "1-3-6h", "0-3-8h",
                   "2-8h", "3-8h", "1-8h", "4-8h", "1-6h")
}
hp_5pt_svm <- list(cost_v = 3.0, sigma_v = 0.4 / 34, eps_v = 0.05)
hp_5pt_xgb <- list(max_depth = 5L, min_child = 10, eta = 0.03, nrounds = 350L)

cl <- makeCluster(N_CORES)
clusterEvalQ(cl, { suppressPackageStartupMessages({ library(kernlab); library(xgboost) }) })

message("Fitting simulation-trained ML, real-data ML, and MLR baselines on key schedules...")
ml_5pt <- fit_ml_and_mlr_bundle(res_u_tr5,   ex_tr_5pt$OC, res_u_5pt, ex_te_5pt$OC, c(0, 2, 4, 6, 8), hp_5pt_svm,  hp_5pt_xgb)
ml_4pt <- fit_ml_and_mlr_bundle(res_u_tr4,   ex_tr_4pt$OC, res_u_4pt, ex_te_4pt$OC, c(0, 2, 4, 8),    hp_0248_svm, hp_0248_xgb)
ml_6h  <- fit_ml_and_mlr_bundle(ex_tr_6h$df, ex_tr_6h$OC,  res_u_6h,  ex_te_6h$OC,  c(0, 2, 4, 6),    hp_0248_svm, hp_0248_xgb)

# Dedicated binary SVM classifiers (0-2-4-8h and 0-3-8h) with discrimination + logistic calibration
eval_bin_clf <- function(ts, lss_lbl, hp_svm) {
  ex_te <- extract_lss_tasks(res_te, obs_te_by, ts)
  X_s  <- build_X_ml(sim_noisy10, as.matrix(sim_noisy10[, paste0("C", ts), drop = FALSE]), ts)
  X_te <- build_X_ml(ex_te$df, ex_te$OC, ts)
  y_3060 <- factor(ifelse(sim_noisy10$AUC_ref >= 30 & sim_noisy10$AUC_ref <= 60, "In", "Out"), levels = c("In", "Out"))
  y_u30  <- factor(ifelse(sim_noisy10$AUC_ref < 30, "Under30", "GE30"), levels = c("Under30", "GE30"))
  b_3060 <- fit_svm_bin_hp(X_s, y_3060, "In",      X_te, hp_svm$cost_v, hp_svm$sigma_v)
  b_u30  <- fit_svm_bin_hp(X_s, y_u30,  "Under30", X_te, hp_svm$cost_v, hp_svm$sigma_v)

  calc_b <- function(pr, cl, yb, tsk) {
    p <- pmin(pmax(pr, 1e-4), 1 - 1e-4); lp <- qlogis(p)
    tp <- sum(cl == 1 & yb == 1); tn <- sum(cl == 0 & yb == 0); fp <- sum(cl == 1 & yb == 0); fn <- sum(cl == 0 & yb == 1)
    rk <- rank(p); n1 <- sum(yb == 1); n0 <- sum(yb == 0)
    auroc <- (sum(rk[yb == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    tibble(
      LSS = lss_lbl, Task = tsk, n_occ = length(yb),
      Obs_Prev_pct = round(100 * mean(yb), 1), Mean_Pred_Prob_pct = round(100 * mean(p), 1),
      Acc_pct = round(100 * (tp + tn) / length(yb), 1), Sens_pct = round(100 * tp / (tp + fn), 1),
      Spec_pct = round(100 * tn / (tn + fp), 1), PPV_pct = round(100 * tp / max(tp + fp, 1), 1),
      NPV_pct = round(100 * tn / max(tn + fn, 1), 1), AUROC = round(auroc, 3),
      Calib_Intercept = round(coef(glm(yb ~ offset(lp), family = binomial()))[1], 3),
      Calib_Slope     = round(coef(glm(yb ~ lp, family = binomial()))[2], 3),
      Brier           = round(mean((p - yb)^2), 4)
    )
  }
  bind_rows(
    calc_b(b_3060$prob, b_3060$pred, as.integer(ex_te$df$AUC_logdown >= 30 & ex_te$df$AUC_logdown <= 60), "Target_30_60"),
    calc_b(b_u30$prob,  b_u30$pred,  as.integer(ex_te$df$AUC_logdown < 30),                               "Underexp_lt30")
  )
}

tab_bin_clf <- bind_rows(
  eval_bin_clf(c(0, 2, 4, 8), "0-2-4-8h", hp_0248_svm),
  eval_bin_clf(c(0, 3, 8),    "0-3-8h",   hp_038_svm)
)
write_csv_safe(tab_bin_clf, file.path(DIR_TABLES, "TableS11_Binary_ML_Classifiers_Discrimination_Calibration.csv"))

# 10-repetition ML training & noise variability audit (base R inside workers)
if (isTRUE(RUN_ML_10_REPETITIONS)) {
  message("Quantifying ML training variability across 10 independent noise/seed repetitions...")
  cl_alive <- exists("cl") && !is.null(tryCatch(clusterEvalQ(cl, 1L), error = function(e) NULL))
  if (!cl_alive) {
    cl <- makeCluster(N_CORES)
    clusterEvalQ(cl, { suppressPackageStartupMessages({ library(kernlab); library(xgboost) }) })
  }

  run_10rep_ml <- function(ts, sc_lbl, te_df, te_OC, tr_df, tr_OC, hp_svm, hp_xgb) {
    X_te <- build_X_ml(te_df, te_OC, ts); X_tr_r <- build_X_ml(tr_df, tr_OC, ts)
    y_tr_r <- log(tr_df$AUC_logdown); ref_v <- te_df$AUC_logdown; a_err_v <- sp_s12$a_err
    clusterExport(cl, varlist = c(
      "sim_noiseless", "c_cols_sim", "a_err_v", "ts", "sc_lbl", "X_te", "X_tr_r", "y_tr_r", "ref_v",
      "hp_svm", "hp_xgb", "build_X_ml", "scale_tr_te", "fit_svm_hp", "fit_xgb_hp"
    ), envir = environment())

    rl <- parLapply(cl, 1:10, function(r) {
      mk_n <- function(sig) {
        set.seed(7000L + r * 13L + round(sig * 100))
        d <- sim_noiseless
        for (cc in c_cols_sim) {
          v <- d[[cc]] * exp(rnorm(nrow(d), 0, sig))
          d[[cc]] <- ifelse(v < 0.5, 0.25, v)
        }
        d
      }
      d10 <- mk_n(0.10); d40 <- mk_n(a_err_v)
      ev1 <- function(df_s, cfg) {
        Xs <- build_X_ml(df_s, as.matrix(df_s[, paste0("C", ts), drop = FALSE]), ts); ys <- log(df_s$AUC_ref)
        ps <- fit_svm_hp(Xs, ys, X_te, hp_svm$cost_v, hp_svm$sigma_v)
        px <- fit_xgb_hp(Xs, ys, X_te, hp_xgb$max_depth, hp_xgb$min_child, hp_xgb$nrounds, seed_x = 8000L + r)
        pes <- (ps - ref_v) / ref_v; pex <- (px - ref_v) / ref_v
        data.frame(Schedule = sc_lbl, Rep = r, Config = cfg, Algo = c("SVM_RBF", "Reg_XGBoost"),
                   rRMSE = c(100 * sqrt(mean(pes^2)), 100 * sqrt(mean(pex^2))),
                   out20 = c(100 * mean(abs(pes) > 0.20), 100 * mean(abs(pex) > 0.20)), stringsAsFactors = FALSE)
      }
      pxr <- fit_xgb_hp(X_tr_r, y_tr_r, X_te, hp_xgb$max_depth, hp_xgb$min_child, hp_xgb$nrounds, seed_x = 9000L + r)
      pexr <- (pxr - ref_v) / ref_v
      rbind(
        ev1(d10, "1_Sim4mod_Noise10"),
        ev1(d40, "2_Sim4mod_Noise40.6"),
        ev1(d40[d40$source_model == "S12_2026", , drop = FALSE], "3_SimS12_Noise40.6_Amortized"),
        ev1(d10[d10$source_model != "S12_2026", , drop = FALSE], "4_LOGO_NoS12_Noise10"),
        data.frame(Schedule = sc_lbl, Rep = r, Config = "5_RealTrain806_XGB", Algo = "Reg_XGBoost",
                   rRMSE = 100 * sqrt(mean(pexr^2)), out20 = 100 * mean(abs(pexr) > 0.20), stringsAsFactors = FALSE)
      )
    })
    bind_rows(rl) %>%
      group_by(Schedule, Config, Algo) %>%
      summarise(n_reps = n(),
                rRMSE_mean_sd = sprintf("%.2f +/- %.2f [%.2f; %.2f]", mean(rRMSE), sd(rRMSE), min(rRMSE), max(rRMSE)),
                out20_mean_sd = sprintf("%.1f +/- %.1f [%.1f; %.1f]", mean(out20), sd(out20), min(out20), max(out20)),
                .groups = "drop")
  }
  tab_ml_10rep <- bind_rows(
    run_10rep_ml(c(0, 2, 4, 6, 8), "0-2-4-6-8h", res_u_5pt, ex_te_5pt$OC, res_u_tr5, ex_tr_5pt$OC, hp_5pt_svm,  hp_5pt_xgb),
    run_10rep_ml(c(0, 2, 4, 8),    "0-2-4-8h",   res_u_4pt, ex_te_4pt$OC, res_u_tr4, ex_tr_4pt$OC, hp_0248_svm, hp_0248_xgb)
  )
  write_csv_safe(tab_ml_10rep, file.path(DIR_TABLES, "TableS12_ML_10Rep_Training_Variability.csv"))
}

try(stopCluster(cl), silent = TRUE)

save_obj(sim_noiseless, sim_noisy10, sim_noisy40, ml_5pt, ml_4pt, ml_6h, tab_bin_clf,
         hp_0248_svm, hp_0248_xgb, hp_038_svm, hp_5pt_svm, hp_5pt_xgb, lss15_vec)
if (exists("tab_ml_10rep")) save_obj(tab_ml_10rep)

stop_log(log_con)
