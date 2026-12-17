# =============================================================================
# Hybrid residual correction (Destere et al., 2022)
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 5, lines 1430-1476 and 1487-1557)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

build_destere_X <- function(OC_mat, EC_mat, bay_df, ts) {
  K <- ncol(OC_mat); OC_s <- pmax(OC_mat, 0.05); EC_s <- pmax(EC_mat, 0.05)
  feat <- list()
  for (j in seq_len(K)) {
    feat[[paste0("OC", j)]]          <- OC_mat[, j]
    feat[[paste0("logOC", j)]]       <- log(OC_s[, j])
    feat[[paste0("EC", j)]]          <- EC_mat[, j]
    feat[[paste0("diff_OC_EC", j)]]  <- OC_mat[, j] - EC_mat[, j]
    feat[[paste0("ratio_OC_EC", j)]] <- pmin(OC_s[, j] / EC_s[, j], 10)
    feat[[paste0("logR_OC_EC", j)]]  <- log(OC_s[, j] / EC_s[, j])
  }
  logR_mat <- log(OC_s / EC_s)
  feat[["mean_logR_OC_EC"]] <- rowMeans(logR_mat)
  feat[["sd_logR_OC_EC"]]   <- apply(logR_mat, 1, sd)
  feat[["last_logR_OC_EC"]] <- logR_mat[, K]
  for (a in seq_len(K - 1)) {
    for (b in (a + 1):K) {
      feat[[paste0("dOC_", a, "_", b)]]  <- OC_mat[, a] - OC_mat[, b]
      feat[[paste0("rOC_", b, "_", a)]]  <- pmin(OC_s[, b] / OC_s[, a], 20)
      feat[[paste0("lrOC_", b, "_", a)]] <- log(OC_s[, b] / OC_s[, a])
    }
  }
  dt_s  <- diff(ts)
  auc_p <- rowSums(sweep(0.5 * (OC_mat[, -K, drop = FALSE] + OC_mat[, -1, drop = FALSE]), 2, dt_s, "*"))
  feat[["log_auc_part"]]  <- log(pmax(auc_p, 0.1))
  feat[["log_auc_fb"]]    <- log(pmax(bay_df$auc_fb_med, 0.1))
  feat[["log_auc_map"]]   <- log(pmax(bay_df$auc_map, 0.1))
  feat[["log_fb_vs_map"]] <- log(pmax(bay_df$auc_fb_med, 0.1) / pmax(bay_df$auc_map, 0.1))
  feat[["log_cl_fb"]]     <- log(pmax(bay_df$cl_fb, 0.05))
  feat[["eta_cl_fb"]]     <- bay_df$eta_cl_fb
  feat[["log_beta_fb"]]   <- log(pmax(bay_df$beta_fb, 1e-4))
  feat[["log_uf1_fb"]]    <- log(pmax(bay_df$uf1_fb, 1e-4))
  feat[["log_ut1_fb"]]    <- log(pmax(bay_df$ut1_fb, 1e-4))
  feat[["log_db2_fb"]]    <- log(pmax(bay_df$db2_fb, 1e-4))
  feat[["cv_post"]]       <- pmin(bay_df$cv_post, 2)
  feat[["iqr_rel_post"]]  <- pmin(bay_df$iqr_rel_post, 3)
  feat[["skew_post"]]     <- pmax(pmin(bay_df$skew_post, 1), -1)
  feat[["log_ess"]]       <- log(pmax(bay_df$ess, 1))
  feat[["log_dose"]]      <- log(bay_df$AMT)
  feat[["PG_early"]]      <- bay_df$PG_early_clean
  feat[["ind_foie"]]      <- as.numeric(bay_df$IND_clean == "1_Foie")
  feat[["ind_cp"]]        <- as.numeric(bay_df$IND_clean == "2_CoeurPoumon")
  feat[["ind_autre"]]     <- as.numeric(bay_df$IND_clean == "3_Autre")
  feat[["sex_0"]]         <- as.numeric(bay_df$SEX_0 == "1_Sex0")
  feat[["ciclo"]]         <- as.numeric(bay_df$COT_ciclo == "1_Ciclo")
  M <- do.call(cbind, feat); M[!is.finite(M)] <- 0; M
}

fit_hyb_destere <- function(tr_df, tr_OC, te_df, te_OC, ts, alpha_fix, sc_lbl) {
  EC_tr <- as.matrix(tr_df[, paste0("EC", seq_along(ts)), drop = FALSE])
  EC_te <- as.matrix(te_df[, paste0("EC", seq_along(ts)), drop = FALSE])
  X_tr  <- build_destere_X(tr_OC, EC_tr, tr_df, ts)
  X_te  <- build_destere_X(te_OC, EC_te, te_df, ts)
  sds <- apply(X_tr, 2, sd); kc <- which(is.finite(sds) & sds > 1e-8)
  X_tr <- X_tr[, kc, drop = FALSE]; X_te <- X_te[, kc, drop = FALSE]
  y_tr <- log(tr_df$AUC_logdown / pmax(tr_df$auc_fb_med, 0.1))

  set.seed(MASTER_SEED)
  up  <- sample(unique(tr_df$ID))
  pf  <- setNames(rep(1:10, length.out = length(up)), as.character(up))
  fid <- unname(pf[as.character(tr_df$ID)])
  cv_g <- cv.glmnet(X_tr, y_tr, alpha = alpha_fix, foldid = fid, standardize = TRUE, keep = TRUE)

  i_min <- which.min(abs(cv_g$lambda - cv_g$lambda.min))
  i_1se <- which.min(abs(cv_g$lambda - cv_g$lambda.1se))

  oof_min <- tr_df$auc_fb_med * exp(pmax(pmin(cv_g$fit.preval[, i_min], 1), -1))
  oof_1se <- tr_df$auc_fb_med * exp(pmax(pmin(cv_g$fit.preval[, i_1se], 1), -1))
  te_log_min <- as.numeric(stats::predict(cv_g, newx = X_te, s = "lambda.min"))
  te_log_1se <- as.numeric(stats::predict(cv_g, newx = X_te, s = "lambda.1se"))
  te_min <- te_df$auc_fb_med * exp(pmax(pmin(te_log_min, 1), -1))
  te_1se <- te_df$auc_fb_med * exp(pmax(pmin(te_log_1se, 1), -1))

  # Extract deployable raw & standardized coefficients (TRIPOD+AI transparency)
  sd_tr <- apply(X_tr, 2, sd)
  ext_cf <- function(s_nm) {
    cf <- as.numeric(stats::coef(cv_g, s = s_nm))
    nm <- rownames(stats::coef(cv_g, s = s_nm))
    tibble(Schedule = sc_lbl, Lambda_Rule = s_nm, Feature = nm,
           Beta_Raw = cf, Beta_Std = c(NA_real_, cf[-1] * sd_tr)) %>%
      dplyr::filter(Feature == "(Intercept)" | abs(Beta_Raw) > 1e-12) %>%
      arrange(desc(Feature == "(Intercept)"), desc(abs(Beta_Std)))
  }

  # 200-replicate patient-bootstrap variable selection stability
  by_id <- split(seq_len(nrow(X_tr)), tr_df$ID); np <- length(by_id)
  sel_min <- integer(ncol(X_tr)); sel_1se <- integer(ncol(X_tr))
  names(sel_min) <- colnames(X_tr); names(sel_1se) <- colnames(X_tr)
  for (b in 1:200) {
    set.seed(5000L + b)
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    fb <- glmnet(X_tr[ix, , drop = FALSE], y_tr[ix], alpha = alpha_fix,
                 lambda = c(cv_g$lambda.1se, cv_g$lambda.min), standardize = TRUE)
    cf_b <- as.matrix(stats::coef(fb))[-1, , drop = FALSE]
    sel_1se <- sel_1se + as.integer(abs(cf_b[, 1]) > 1e-12)
    sel_min <- sel_min + as.integer(abs(cf_b[, 2]) > 1e-12)
  }
  stab_df <- tibble(Schedule = sc_lbl, Feature = colnames(X_tr),
                    Sel_Freq_lam_min_pct = round(100 * sel_min / 200, 1),
                    Sel_Freq_lam_1se_pct = round(100 * sel_1se / 200, 1)) %>%
    arrange(desc(Sel_Freq_lam_1se_pct), desc(Sel_Freq_lam_min_pct))

  audit_corr <- bind_rows(
    tibble(Schedule = sc_lbl, Rule = "lambda.min (pre-specified)", n_nonzero = nrow(ext_cf("lambda.min")) - 1L,
           n_clipped = sum(abs(te_log_min) >= 1.0),
           log_corr_min = round(min(te_log_min), 3), log_corr_med = round(median(te_log_min), 3),
           log_corr_max = round(max(te_log_min), 3), mult_min = round(min(te_min / te_df$auc_fb_med), 3),
           mult_max = round(max(te_min / te_df$auc_fb_med), 3)),
    tibble(Schedule = sc_lbl, Rule = "lambda.1se (post-hoc)", n_nonzero = nrow(ext_cf("lambda.1se")) - 1L,
           n_clipped = sum(abs(te_log_1se) >= 1.0),
           log_corr_min = round(min(te_log_1se), 3), log_corr_med = round(median(te_log_1se), 3),
           log_corr_max = round(max(te_log_1se), 3), mult_min = round(min(te_1se / te_df$auc_fb_med), 3),
           mult_max = round(max(te_1se / te_df$auc_fb_med), 3))
  )

  list(oof_min = oof_min, oof_1se = oof_1se, te_min = te_min, te_1se = te_1se,
       coef_min = ext_cf("lambda.min"), coef_1se = ext_cf("lambda.1se"),
       stab = stab_df, audit = audit_corr)
}
