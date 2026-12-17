# =============================================================================
# Pure machine learning: features, learners and fitting bundle
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 6.2-6.3, lines 1777-1829 and 1853-1898)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

build_X_ml <- function(df_meta, C_mat, ts) {
  C_pos <- pmax(C_mat, 0.25); K <- ncol(C_mat)
  feat <- list(AMT = df_meta$AMT, log_AMT = log(df_meta$AMT))
  for (j in seq_len(K)) {
    tj <- gsub("\\.", "p", as.character(ts[j]))
    feat[[paste0("C_", tj)]] <- C_mat[, j]; feat[[paste0("logC_", tj)]] <- log(C_pos[, j])
  }
  for (a in seq_len(K - 1)) {
    for (b in (a + 1):K) {
      ta <- gsub("\\.", "p", as.character(ts[a])); tb <- gsub("\\.", "p", as.character(ts[b]))
      feat[[paste0("dC_", tb, "_", ta)]]  <- C_mat[, b] - C_mat[, a]
      feat[[paste0("lrC_", tb, "_", ta)]] <- pmax(pmin(log(C_pos[, b] / C_pos[, a]), 4.0), -4.0)
    }
  }
  dt_s  <- diff(ts)
  auc_p <- rowSums(sweep(0.5 * (C_mat[, -K, drop = FALSE] + C_mat[, -1, drop = FALSE]), 2, dt_s, "*"))
  feat[["auc_part"]] <- auc_p; feat[["log_auc_part"]] <- log(pmax(auc_p, 0.25))
  M <- do.call(cbind, feat); M[!is.finite(M)] <- 0; M
}

scale_tr_te <- function(X_tr, X_te, clip_z = 8.0) {
  mu <- colMeans(X_tr); sds <- apply(X_tr, 2, sd); keep <- which(is.finite(sds) & sds > 1e-8)
  list(X_tr = pmax(pmin(scale(X_tr[, keep, drop = FALSE], center = mu[keep], scale = sds[keep]), clip_z), -clip_z),
       X_te = pmax(pmin(scale(X_te[, keep, drop = FALSE], center = mu[keep], scale = sds[keep]), clip_z), -clip_z))
}

fit_svm_hp <- function(X_tr, y_tr, X_te, C_v, sig_v) {
  sc <- scale_tr_te(X_tr, X_te)
  mod <- kernlab::ksvm(x = sc$X_tr, y = y_tr, type = "eps-svr", kernel = "rbfdot",
                       kpar = list(sigma = sig_v), C = C_v, epsilon = 0.05, scaled = FALSE)
  exp(as.numeric(kernlab::predict(mod, sc$X_te)))
}

fit_xgb_hp <- function(X_tr, y_tr, X_te, depth, min_c, nrounds, seed_x = 2026L) {
  set.seed(seed_x)
  dtr <- xgboost::xgb.DMatrix(data = X_tr, label = y_tr)
  dte <- xgboost::xgb.DMatrix(data = X_te)
  mod <- xgboost::xgb.train(params = list(objective = "reg:squarederror", max_depth = as.integer(depth),
                                          min_child_weight = min_c, eta = 0.03, subsample = 0.75,
                                          colsample_bytree = 0.75, lambda = 2, nthread = 1L),
                            data = dtr, nrounds = as.integer(nrounds), verbose = 0)
  exp(as.numeric(stats::predict(mod, dte)))
}

fit_svm_bin_hp <- function(X_tr, y_fac, pos_lvl, X_te, C_v, sig_v) {
  sc <- scale_tr_te(X_tr, X_te)
  set.seed(2026)
  mod <- kernlab::ksvm(x = sc$X_tr, y = y_fac, type = "C-svc", kernel = "rbfdot",
                       kpar = list(sigma = sig_v), C = C_v, prob.model = TRUE, scaled = FALSE)
  pr_m <- kernlab::predict(mod, sc$X_te, type = "probabilities")
  cl_v <- as.character(kernlab::predict(mod, sc$X_te, type = "response"))
  list(prob = as.numeric(pr_m[, pos_lvl]), pred = as.integer(cl_v == pos_lvl))
}

fit_ml_and_mlr_bundle <- function(tr_df, tr_OC, te_df, te_OC, ts, hp_svm, hp_xgb) {
  X_tr <- build_X_ml(tr_df, tr_OC, ts); X_te <- build_X_ml(te_df, te_OC, ts)
  y_tr <- log(tr_df$AUC_logdown)

  # 10-fold patient-grouped OOF for real-data ML and real-data MLR (for pooled >9h analysis)
  set.seed(MASTER_SEED)
  up  <- sample(unique(tr_df$ID))
  pf  <- setNames(rep(1:10, length.out = length(up)), as.character(up))
  fid <- unname(pf[as.character(tr_df$ID)])
  oof_r_svm <- numeric(nrow(X_tr)); oof_r_xgb <- numeric(nrow(X_tr)); oof_mlr <- numeric(nrow(X_tr))

  df_mlr_tr <- bind_cols(tibble(AUC = tr_df$AUC_logdown, AMT = tr_df$AMT),
                         as_tibble(tr_OC, .name_repair = ~ paste0("C", seq_along(ts))))
  df_mlr_te <- bind_cols(tibble(AMT = te_df$AMT),
                         as_tibble(te_OC, .name_repair = ~ paste0("C", seq_along(ts))))

  for (f in 1:10) {
    tr <- which(fid != f); te <- which(fid == f)
    oof_r_svm[te] <- fit_svm_hp(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE], hp_svm$cost_v, hp_svm$sigma_v)
    oof_r_xgb[te] <- fit_xgb_hp(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE], hp_xgb$max_depth, hp_xgb$min_child, hp_xgb$nrounds)
    lm_f <- lm(AUC ~ ., data = df_mlr_tr[tr, , drop = FALSE])
    oof_mlr[te] <- pmax(as.numeric(stats::predict(lm_f, newdata = df_mlr_tr[te, , drop = FALSE])), 1.0)
  }
  te_r_svm <- fit_svm_hp(X_tr, y_tr, X_te, hp_svm$cost_v, hp_svm$sigma_v)
  te_r_xgb <- fit_xgb_hp(X_tr, y_tr, X_te, hp_xgb$max_depth, hp_xgb$min_child, hp_xgb$nrounds)
  te_mlr   <- pmax(as.numeric(stats::predict(lm(AUC ~ ., data = df_mlr_tr), newdata = df_mlr_te)), 1.0)

  # Simulation-trained ML configurations
  pred_sim <- function(df_s) {
    Xs <- build_X_ml(df_s, as.matrix(df_s[, paste0("C", ts), drop = FALSE]), ts); ys <- log(df_s$AUC_ref)
    list(
      tr_svm = fit_svm_hp(Xs, ys, X_tr, hp_svm$cost_v, hp_svm$sigma_v),
      tr_xgb = fit_xgb_hp(Xs, ys, X_tr, hp_xgb$max_depth, hp_xgb$min_child, hp_xgb$nrounds),
      te_svm = fit_svm_hp(Xs, ys, X_te, hp_svm$cost_v, hp_svm$sigma_v),
      te_xgb = fit_xgb_hp(Xs, ys, X_te, hp_xgb$max_depth, hp_xgb$min_child, hp_xgb$nrounds)
    )
  }
  s10   <- pred_sim(sim_noisy10)
  s40   <- pred_sim(sim_noisy40)
  s1240 <- pred_sim(sim_noisy40 %>% dplyr::filter(source_model == "S12_2026"))
  nos12 <- pred_sim(sim_noisy10 %>% dplyr::filter(source_model != "S12_2026"))

  list(real = list(oof_svm = oof_r_svm, oof_xgb = oof_r_xgb, te_svm = te_r_svm, te_xgb = te_r_xgb),
       mlr  = list(oof = oof_mlr, te = te_mlr),
       s10 = s10, s40 = s40, s1240 = s1240, nos12 = nos12)
}
