# =============================================================================
# MAP-BE and full Bayesian estimation with model S12
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 4.1, lines 826-1126; 4.3 helpers, lines 1251-1292 and 1306-1323)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

w_quantile <- function(v, w, probs) {
  ok <- is.finite(v) & is.finite(w) & w >= 0
  if (!any(ok)) return(rep(NA_real_, length(probs)))
  vo <- v[ok]; wo <- w[ok]; wo <- wo / sum(wo)
  o <- order(vo); vo <- vo[o]; cw <- cumsum(wo[o])
  vapply(probs, function(pr) vo[which(cw >= pr)[1]], numeric(1))
}

make_obj_s12_exact <- function(t_obs, y_obs, cens_obs, log_mu, amt, sp) {
  idx_R <- sp$idx_R; Sig_inv <- sp$Sig_inv; db1_fix <- sp$db1_fix; a_use <- sp$a_err
  log_y <- log(pmax(y_obs, 1e-12)); has_cens <- any(cens_obs == 1L)
  function(eta) {
    lp <- log_mu; lp[idx_R] <- lp[idx_R] + eta
    cc <- cc_s12_exact_vec(t_obs, exp(lp), amt, db1_fix = db1_fix, tau = 12)
    if (any(!is.finite(cc))) return(1e12)
    ll_o <- if (has_cens) {
      ifelse(cens_obs == 1L, -2 * pnorm((log_y - log(cc)) / a_use, log.p = TRUE), ((log_y - log(cc)) / a_use)^2)
    } else ((log_y - log(cc)) / a_use)^2
    val <- sum(ll_o) + sum(eta * as.vector(Sig_inv %*% eta))
    if (!is.finite(val)) 1e12 else val
  }
}

laplace_cov_from_obj <- function(obj_fn, eta_map, Sig_inv, eps = 1e-3) {
  d <- length(eta_map); f0 <- obj_fn(eta_map); H <- matrix(0, d, d)
  for (i in seq_len(d)) {
    ei <- numeric(d); ei[i] <- eps
    H[i, i] <- (obj_fn(eta_map + ei) - 2 * f0 + obj_fn(eta_map - ei)) / (eps^2)
    if (i < d) {
      for (j in (i + 1):d) {
        ej <- numeric(d); ej[j] <- eps
        v_ij <- (obj_fn(eta_map + ei + ej) - obj_fn(eta_map + ei - ej) -
                 obj_fn(eta_map - ei + ej) + obj_fn(eta_map - ei - ej)) / (4 * eps^2)
        H[i, j] <- v_ij; H[j, i] <- v_ij
      }
    }
  }
  P_lap <- 0.5 * (0.5 * (H + t(H)))
  ev <- eigen(P_lap, symmetric = TRUE)
  p_min <- max(0.25 * min(diag(Sig_inv)), 1e-3)
  vals  <- pmin(pmax(ev$values, p_min), 1e4)
  list(
    Prec_lap   = ev$vectors %*% diag(vals, d, d) %*% t(ev$vectors),
    L_lap      = ev$vectors %*% diag(1 / sqrt(vals), d, d) %*% t(ev$vectors),
    logdet_lap = -sum(log(vals))
  )
}

calc_split_rhat <- function(mat_chains) {
  n_p <- nrow(mat_chains); h <- floor(n_p / 2)
  M8 <- cbind(mat_chains[1:h, , drop = FALSE], mat_chains[(n_p - h + 1):n_p, , drop = FALSE])
  m_c <- colMeans(M8); v_c <- apply(M8, 2, var)
  W <- mean(v_c); B <- h * var(m_c)
  if (!is.finite(W) || W <= 1e-12) return(1.0)
  sqrt(((h - 1) / h * W + B / h) / W)
}

calc_ess_mcmc <- function(mat_chains) {
  n_p <- nrow(mat_chains); tot <- 0
  for (c in seq_len(ncol(mat_chains))) {
    x <- mat_chains[, c]
    if (sd(x) < 1e-10) { tot <- tot + 1; next }
    ac <- as.numeric(acf(x, lag.max = min(200L, n_p - 2L), plot = FALSE)$acf)[-1]
    tau_i <- 1; k <- 1
    while (k + 1 <= length(ac)) {
      pk <- ac[k] + ac[k + 1]
      if (!is.finite(pk) || pk <= 0) break
      tau_i <- tau_i + 2 * pk; k <- k + 2
    }
    tot <- tot + n_p / max(tau_i, 1)
  }
  tot
}

integrate_0_8_mat <- function(pm_mat, amt, db1_fix = 20) {
  tg <- seq(0, 8, by = 0.25)
  C_m <- matrix(NA_real_, nrow = nrow(pm_mat), ncol = length(tg))
  for (j in seq_along(tg)) C_m[, j] <- cc_s12_exact_mat(tg[j], pm_mat, amt, db1_fix = db1_fix, tau = 12)
  0.25 * (0.5 * C_m[, 1] + rowSums(C_m[, 2:(ncol(C_m) - 1), drop = FALSE]) + 0.5 * C_m[, ncol(C_m)])
}

# 4-chain hybrid Metropolis-Hastings (adaptive Laplace random-walk + 15% independent Student-t mode-hopping)
run_mcmc_4chains_hybrid <- function(obj_fn, eta_map, eta_alt, lap, log_mu, amt, t_obs, sp,
                                    n_iter = 8000L, n_burn = 2000L, seed_base = 2026L, calc_auc08 = FALSE) {
  d <- length(eta_map); n_post <- n_iter - n_burn; df_t <- 5
  Sig_inv <- sp$Sig_inv; L_sig <- sp$L_sig
  logdet_sig <- -as.numeric(determinant(Sig_inv, logarithm = TRUE)$modulus)
  s0 <- 1.2; s1 <- 1.4

  log_q_ind <- function(ev) {
    q0 <- sum(ev * as.vector(Sig_inv %*% ev))
    dm <- ev - eta_map
    ql <- sum(dm * as.vector(lap$Prec_lap %*% dm))
    l0 <- -0.5 * logdet_sig      - d * log(s0) - 0.5 * (df_t + d) * log1p(q0 / (df_t * s0^2))
    l1 <- -0.5 * lap$logdet_lap  - d * log(s1) - 0.5 * (df_t + d) * log1p(ql / (df_t * s1^2))
    lmx <- max(l0, l1)
    lmx + log(0.25 * exp(l0 - lmx) + 0.75 * exp(l1 - lmx))
  }

  set.seed(seed_base)
  starts <- list(
    eta_map,
    eta_alt,
    pmax(pmin(eta_map + as.vector(0.6 * (rnorm(d) %*% lap$L_lap)), 5.5), -5.5),
    pmax(pmin(eta_map + as.vector(0.6 * (rnorm(d) %*% lap$L_lap)), 5.5), -5.5)
  )
  auc_chains <- matrix(NA_real_, nrow = n_post, ncol = 4)
  thin_idx   <- round(seq(1, n_post, length.out = 250L))
  eta_thin   <- matrix(NA_real_, nrow = 1000L, ncol = d)
  acc_rates  <- numeric(4)

  for (ch in 1:4) {
    set.seed(seed_base + ch * 97L)
    cur_eta <- starts[[ch]]
    cur_lp  <- -0.5 * obj_fn(cur_eta)
    log_s   <- log(2.38 / sqrt(d))
    Z <- matrix(rnorm(n_iter * d), n_iter, d)
    U <- log(runif(n_iter))
    acc_win <- 0L; n_rw_win <- 0L; acc_post <- 0L
    eta_keep <- matrix(NA_real_, nrow = n_post, ncol = d)

    for (it in seq_len(n_iter)) {
      if (it %% 6L == 0L) {
        # Independent mode-hopping proposal from defensive Student-t mixture
        t_draw <- rnorm(d) / sqrt(rchisq(1, df_t) / df_t)
        if (runif(1) < 0.25) {
          prop <- as.vector((t_draw %*% L_sig) * s0)
        } else {
          prop <- eta_map + as.vector((t_draw %*% lap$L_lap) * s1)
        }
        if (max(abs(prop)) <= 6.5) {
          prop_lp <- -0.5 * obj_fn(prop)
          log_mh  <- (prop_lp - cur_lp) + (log_q_ind(cur_eta) - log_q_ind(prop))
          if (is.finite(log_mh) && U[it] < log_mh) {
            cur_eta <- prop; cur_lp <- prop_lp
            if (it > n_burn) acc_post <- acc_post + 1L
          }
        }
      } else {
        # Local adaptive Laplace random-walk proposal
        sc <- exp(log_s)
        prop <- cur_eta + as.vector(sc * (Z[it, ] %*% lap$L_lap))
        if (it <= 1500L) n_rw_win <- n_rw_win + 1L
        if (max(abs(prop)) <= 6.5) {
          prop_lp <- -0.5 * obj_fn(prop)
          if (is.finite(prop_lp) && U[it] < (prop_lp - cur_lp)) {
            cur_eta <- prop; cur_lp <- prop_lp
            if (it <= 1500L) acc_win <- acc_win + 1L
            if (it > n_burn) acc_post <- acc_post + 1L
          }
        }
      }
      if (it <= 1500L && (it %% 60L == 0L) && n_rw_win > 0L) {
        ar <- acc_win / n_rw_win
        log_s <- min(max(log_s + 0.25 * (ar - 0.24), log(0.05)), log(3.0))
        acc_win <- 0L; n_rw_win <- 0L
      }
      if (it > n_burn) {
        ip <- it - n_burn
        eta_keep[ip, ] <- cur_eta
        auc_chains[ip, ch] <- amt / exp(log_mu[1] + cur_eta[1])
      }
    }
    acc_rates[ch] <- acc_post / n_post
    eta_thin[((ch - 1L) * 250L + 1L):(ch * 250L), ] <- eta_keep[thin_idx, , drop = FALSE]
  }

  rhat_val <- calc_split_rhat(log(pmax(auc_chains, 1e-6)))
  ess_val  <- calc_ess_mcmc(log(pmax(auc_chains, 1e-6)))
  auc_all  <- as.vector(auc_chains)
  qs       <- unname(quantile(auc_all, c(0.025, 0.25, 0.50, 0.75, 0.975)))
  auc_med  <- qs[3]; auc_mean <- mean(auc_all); auc_sd <- sd(auc_all)

  lp_th <- matrix(rep(log_mu, each = nrow(eta_thin)), nrow = nrow(eta_thin))
  lp_th[, sp$idx_R] <- lp_th[, sp$idx_R] + eta_thin
  pm_th <- exp(lp_th)
  ec_vec <- vapply(seq_along(t_obs), function(j) {
    ccj <- cc_s12_exact_mat(t_obs[j], pm_th, amt, sp$db1_fix, tau = 12)
    exp(mean(log(pmax(ccj, 1e-6))))
  }, numeric(1))
  auc08_fb <- if (calc_auc08) median(integrate_0_8_mat(pm_th[seq(1, 1000, by = 4), , drop = FALSE], amt, sp$db1_fix)) else NA_real_

  list(
    auc_fb_med = auc_med, auc_fb_mean = auc_mean, cri_lo = qs[1], cri_hi = qs[5],
    cv_post = auc_sd / max(auc_mean, 1e-6), iqr_rel_post = (qs[4] - qs[2]) / max(auc_med, 1e-6),
    skew_post = log(max(auc_mean, 1e-6) / max(auc_med, 1e-6)),
    ess_final = ess_val, rhat = rhat_val, acc_rate = mean(acc_rates),
    cl_fb = amt / auc_med, beta_fb = median(pm_th[, 2]), uf1_fb = median(pm_th[, 5]),
    ut1_fb = median(pm_th[, 6]), db2_fb = median(pm_th[, 8]),
    eta_cl_fb = log(amt / auc_med) - log_mu[1], ec_vec = ec_vec, auc08_fb = auc08_fb
  )
}

fit_fb_unified <- function(t_obs, y_obs, cens_obs, log_mu, amt, sp, T_pool,
                           ess_thresh = 100, df_t = 5, calc_auc08 = FALSE, want_ec = FALSE, seed_mc = 2026L) {
  idx_R <- sp$idx_R; idx_ut1 <- sp$idx_ut1_in_R; Sig_inv <- sp$Sig_inv; L_sig <- sp$L_sig
  logdet_sig <- -as.numeric(determinant(Sig_inv, logarithm = TRUE)$modulus)
  db1_fix <- sp$db1_fix; a_use <- sp$a_err
  log_y <- log(pmax(y_obs, 1e-12)); n_t <- length(t_obs); n_r <- length(idx_R); tau <- 12
  obj_fn <- make_obj_s12_exact(t_obs, y_obs, cens_obs, log_mu, amt, sp)

  # Multi-start MAP-BE optimization
  lb <- rep(-6, n_r); ub <- rep(6, n_r)
  grid_u <- seq(-2.8, 2.8, length.out = 9)
  gv <- vapply(grid_u, function(u0) { e0 <- numeric(n_r); e0[idx_ut1] <- u0; obj_fn(e0) }, numeric(1))
  starts <- unique(c(0.0, grid_u[order(gv)[1:2]]))
  sols <- list()
  for (u0 in starts) {
    e0 <- numeric(n_r); e0[idx_ut1] <- u0
    opt <- tryCatch({
      f1 <- nlminb(e0, obj_fn, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120, rel.tol = 1e-6))
      list(par = f1$par, value = f1$objective)
    }, error = function(e) {
      f2 <- optim(e0, obj_fn, method = "L-BFGS-B", lower = lb, upper = ub, control = list(maxit = 200))
      list(par = f2$par, value = f2$value)
    })
    sols[[length(sols) + 1]] <- opt
  }
  vals_s <- vapply(sols, function(s) if (is.finite(s$value)) s$value else Inf, numeric(1))
  ord_s  <- order(vals_s)
  eta_map <- sols[[ord_s[1]]]$par
  eta_alt <- if (length(ord_s) >= 2 && is.finite(vals_s[ord_s[2]])) sols[[ord_s[2]]]$par else numeric(n_r)

  lp_m <- log_mu; lp_m[idx_R] <- lp_m[idx_R] + eta_map; p_map <- exp(lp_m)
  auc_map <- amt / p_map[1]; eta_cl_map <- eta_map[1]
  auc08_map <- if (calc_auc08) integrate_0_8_mat(matrix(p_map, 1), amt, db1_fix)[1] else NA_real_

  lap <- laplace_cov_from_obj(obj_fn, eta_map, Sig_inv)

  # 3-component Laplace-adaptive defensive Student-t importance sampling (12,000 draws)
  s0 <- 1.2; s1 <- 1.0; s2 <- 1.7
  eta_mat <- rbind((T_pool$T0 %*% L_sig) * s0,
                   sweep((T_pool$T1 %*% lap$L_lap) * s1, 2, eta_map, "+"),
                   sweep((T_pool$T2 %*% lap$L_lap) * s2, 2, eta_map, "+"))
  M_tot <- nrow(eta_mat)
  Q0 <- rowSums((eta_mat %*% Sig_inv) * eta_mat)
  dm <- sweep(eta_mat, 2, eta_map, "-"); Ql <- rowSums((dm %*% lap$Prec_lap) * dm)
  logp <- -0.5 * Q0
  l0 <- -0.5 * logdet_sig     - n_r * log(s0) - 0.5 * (df_t + n_r) * log1p(Q0 / (df_t * s0^2))
  l1 <- -0.5 * lap$logdet_lap - n_r * log(s1) - 0.5 * (df_t + n_r) * log1p(Ql / (df_t * s1^2))
  l2 <- -0.5 * lap$logdet_lap - n_r * log(s2) - 0.5 * (df_t + n_r) * log1p(Ql / (df_t * s2^2))
  lmx <- pmax(l0, l1, l2); logq <- lmx + log(0.20 * exp(l0 - lmx) + 0.40 * exp(l1 - lmx) + 0.40 * exp(l2 - lmx))
  lp_mat <- matrix(rep(log_mu, each = M_tot), nrow = M_tot); lp_mat[, idx_R] <- lp_mat[, idx_R] + eta_mat; pm <- exp(lp_mat)

  CC_mat <- if (want_ec) matrix(NA_real_, nrow = M_tot, ncol = n_t) else NULL
  loglik <- numeric(M_tot)
  for (j in seq_len(n_t)) {
    ccj <- cc_s12_exact_mat(t_obs[j], pm, amt, db1_fix, tau = tau)
    if (want_ec) CC_mat[, j] <- ccj
    z_j <- (log_y[j] - log(pmax(ccj, 1e-12))) / a_use
    loglik <- if (cens_obs[j] == 1L) loglik + pnorm(z_j, log.p = TRUE) else loglik - 0.5 * (z_j^2)
  }
  logw <- loglik + logp - logq
  logw[!is.finite(logw) | (apply(abs(eta_mat), 1, max) > 6.5)] <- -Inf

  ess_is <- 0
  if (any(is.finite(logw))) {
    w <- exp(logw - max(logw)); w <- w / sum(w); ess_is <- 1 / sum(w^2)
  }

  if (ess_is < ess_thresh) {
    mc <- run_mcmc_4chains_hybrid(obj_fn, eta_map, eta_alt, lap, log_mu, amt, t_obs, sp,
                                  n_iter = 8000L, n_burn = 2000L, seed_base = seed_mc, calc_auc08 = calc_auc08)
    out <- c(auc_map = auc_map, eta_cl_map = eta_cl_map,
             auc_fb_med = mc$auc_fb_med, auc_fb_mean = mc$auc_fb_mean,
             cri_lo = mc$cri_lo, cri_hi = mc$cri_hi,
             cv_post = mc$cv_post, iqr_rel_post = mc$iqr_rel_post, skew_post = mc$skew_post,
             ess_is = ess_is, ess = mc$ess_final, used_mcmc = 1, rhat = mc$rhat, acc_rate = mc$acc_rate,
             cl_fb = mc$cl_fb, beta_fb = mc$beta_fb, uf1_fb = mc$uf1_fb, ut1_fb = mc$ut1_fb,
             db2_fb = mc$db2_fb, eta_cl_fb = mc$eta_cl_fb,
             auc08_map = auc08_map, auc08_fb = mc$auc08_fb)
    if (want_ec) out <- c(out, setNames(mc$ec_vec, paste0("EC", seq_len(n_t))))
    return(out)
  }

  auc_v <- amt / pm[, 1]; ok <- is.finite(auc_v) & auc_v > 0
  w <- w[ok] / sum(w[ok]); auc_v <- auc_v[ok]; pm_ok <- pm[ok, , drop = FALSE]
  qs <- w_quantile(auc_v, w, c(0.025, 0.25, 0.50, 0.75, 0.975))
  auc_med <- qs[3]; auc_mean <- sum(w * auc_v); auc_sd <- sqrt(max(sum(w * (auc_v - auc_mean)^2), 0))
  auc08_fb <- NA_real_
  if (calc_auc08) {
    set.seed(seed_mc); ix_s <- sample.int(nrow(pm_ok), size = 250L, replace = TRUE, prob = w)
    auc08_fb <- median(integrate_0_8_mat(pm_ok[ix_s, , drop = FALSE], amt, db1_fix))
  }
  out <- c(auc_map = auc_map, eta_cl_map = eta_cl_map,
           auc_fb_med = auc_med, auc_fb_mean = auc_mean,
           cri_lo = qs[1], cri_hi = qs[5],
           cv_post = auc_sd / max(auc_mean, 1e-6), iqr_rel_post = (qs[4] - qs[2]) / max(auc_med, 1e-6),
           skew_post = log(max(auc_mean, 1e-6) / max(auc_med, 1e-6)),
           ess_is = ess_is, ess = ess_is, used_mcmc = 0, rhat = NA_real_, acc_rate = NA_real_,
           cl_fb = amt / auc_med, beta_fb = w_quantile(pm_ok[, 2], w, 0.5),
           uf1_fb = w_quantile(pm_ok[, 5], w, 0.5), ut1_fb = w_quantile(pm_ok[, 6], w, 0.5),
           db2_fb = w_quantile(pm_ok[, 8], w, 0.5), eta_cl_fb = log(amt / auc_med) - log_mu[1],
           auc08_map = auc08_map, auc08_fb = auc08_fb)
  if (want_ec) {
    CC_ok <- CC_mat[ok, , drop = FALSE]
    ec_v <- vapply(seq_len(n_t), function(j) exp(sum(w * log(pmax(CC_ok[, j], 1e-6)))), numeric(1))
    out <- c(out, setNames(ec_v, paste0("EC", seq_len(n_t))))
  }
  out
}

make_T_pool <- function(sd_val, n_r, df_t = 5) {
  set.seed(sd_val)
  list(
    T0 = matrix(rnorm(2400L * n_r), 2400L, n_r) / sqrt(rchisq(2400L, df_t) / df_t),
    T1 = matrix(rnorm(4800L * n_r), 4800L, n_r) / sqrt(rchisq(4800L, df_t) / df_t),
    T2 = matrix(rnorm(4800L * n_r), 4800L, n_r) / sqrt(rchisq(4800L, df_t) / df_t)
  )
}

extract_lss_tasks <- function(df_meta, obs_list, ts_vec = NULL, use_nominal = FALSE) {
  tasks <- list(); ok_k <- integer(0); OC_l <- list(); dev_min <- numeric(0)
  for (k in seq_len(nrow(df_meta))) {
    sub <- obs_list[[paste(df_meta$ID[k], df_meta$OCC[k], sep = "_")]]
    if (is.null(sub)) next
    if (is.null(ts_vec)) {
      pk <- seq_len(nrow(sub)); t_use <- sub$TIME
    } else {
      pk <- integer(length(ts_vec)); valid <- TRUE
      for (j in seq_along(ts_vec)) {
        dt <- abs(sub$TIME - ts_vec[j]); im <- which.min(dt)
        if (length(im) == 0 || dt[im] > 0.25 || im %in% pk[seq_len(j - 1)]) { valid <- FALSE; break }
        pk[j] <- im
      }
      if (!valid) next
      dev_min <- c(dev_min, abs(sub$TIME[pk] - ts_vec) * 60)
      t_use <- if (use_nominal) ts_vec else sub$TIME[pk]
    }
    ok_k <- c(ok_k, k)
    if (!is.null(ts_vec)) OC_l[[length(OC_l) + 1]] <- sub$DV_eff[pk]
    tasks[[length(tasks) + 1]] <- list(
      ID = df_meta$ID[k], OCC = df_meta$OCC[k],
      t = t_use, y = sub$DV[pk], c = sub$CENS[pk],
      amt = df_meta$AMT[k], lm = get_lm_s12(df_meta[k, ], sp_s12),
      ciclo = df_meta$CIC_bin[k], ind = df_meta$IND_raw[k]
    )
  }
  list(tasks = tasks, df = df_meta[ok_k, ],
       OC = if (length(OC_l) > 0) do.call(rbind, OC_l) else NULL, dev_min = dev_min)
}

run_unified_s12 <- function(ex_obj, calc_auc08 = FALSE, want_ec = FALSE, run_pub_map = FALSE, seed_mc = 2026L) {
  tks <- ex_obj$tasks
  clusterExport(cl, varlist = c("tks", "calc_auc08", "want_ec", "run_pub_map", "seed_mc"), envir = environment())
  mat <- do.call(rbind, parLapply(cl, seq_along(tks), function(i) {
    tk <- tks[[i]]
    r_s12 <- fit_fb_unified(tk$t, tk$y, tk$c, tk$lm, tk$amt, sp_s12, Tp_2026,
                            ess_thresh = 100, calc_auc08 = calc_auc08, want_ec = want_ec, seed_mc = seed_mc + i)
    if (run_pub_map) {
      w_v <- fit_map_winter(tk$t, tk$y, tk$c, tk$amt, sigma_log = SIGMA_LOG_WINTER)
      c_v <- fit_map_chen(tk$t, tk$y, tk$c, tk$amt, tk$ciclo)
      f_v <- fit_map_fromage(tk$t, tk$y, tk$c, tk$amt, tk$ind)
      c(r_s12, auc_map_winter = w_v, auc_map_chen = c_v, auc_map_fromage = f_v)
    } else {
      r_s12
    }
  }))
  bind_cols(ex_obj$df, as_tibble(mat))
}
