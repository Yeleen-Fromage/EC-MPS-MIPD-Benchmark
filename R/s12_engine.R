# =============================================================================
# Exact analytical steady-state engine of model S12
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (lines 306-427)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

# ============================================================
# 2. EXACT ANALYTICAL STEADY-STATE S12 MODEL (SHARED ENGINE)
#    Explicit periodic summation m = 0..4 with exact incomplete gamma CDF
#    plus geometric tail from s5 = t + 60 h (eliminates tail divergence at low db2)
# ============================================================
cc_s12_exact_mat <- function(tj, pm, amt, db1_fix = 20, tau = 12) {
  CL_F <- pm[, 1]; beta <- pm[, 2]; d_al <- pm[, 3]; al <- beta + d_al
  f_al <- pm[, 4] / (1 + pm[, 4]); f1 <- pm[, 5] / (1 + pm[, 5])
  tp1  <- 0.25 + 7.25 * (pm[, 6] / (1 + pm[, 6]))
  rt1  <- al + db1_fix; sh1 <- rt1 * tp1
  sh2  <- pm[, 7]; db2 <- pm[, 8]; rt2 <- al + db2
  db1_b <- d_al + db1_fix; db2_b <- d_al + db2
  coef1 <- (f_al * al) / CL_F; coef2 <- ((1 - f_al) * beta) / CL_F
  lg1_a <- sh1 * log(rt1 / db1_fix); lg1_b <- sh1 * log(rt1 / db1_b)
  lg2_a <- sh2 * log(rt2 / db2);     lg2_b <- sh2 * log(rt2 / db2_b)

  c_tot <- numeric(nrow(pm))
  for (m in 0:4) {
    sm <- tj + m * tau
    if (sm > 0) {
      p1a <- exp(pmin(pgamma(db1_fix * sm, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * sm,   500))
      p1b <- exp(pmin(pgamma(db1_b   * sm, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * sm, 500))
      p2a <- exp(pmin(pgamma(db2     * sm, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * sm,   500))
      p2b <- exp(pmin(pgamma(db2_b   * sm, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * sm, 500))
      c_tot <- c_tot + amt * (f1 * (coef1 * p1a + coef2 * p1b) + (1 - f1) * (coef1 * p2a + coef2 * p2b))
    }
  }
  s5 <- tj + 5 * tau
  den_a <- pmax(1 - exp(-al * tau), 1e-6)
  den_b <- pmax(1 - exp(-beta * tau), 1e-6)
  p1a_t <- exp(pmin(pgamma(db1_fix * s5, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * s5,   500)) / den_a
  p1b_t <- exp(pmin(pgamma(db1_b   * s5, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * s5, 500)) / den_b
  p2a_t <- exp(pmin(pgamma(db2     * s5, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * s5,   500)) / den_a
  p2b_t <- exp(pmin(pgamma(db2_b   * s5, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * s5, 500)) / den_b
  c_tot <- c_tot + amt * (f1 * (coef1 * p1a_t + coef2 * p1b_t) + (1 - f1) * (coef1 * p2a_t + coef2 * p2b_t))
  pmax(c_tot, 1e-6)
}

# Vectorized over time t_obs for a single parameter vector p (length 8)
cc_s12_exact_vec <- function(t_obs, p, amt, db1_fix = 20, tau = 12) {
  CL_F <- p[1]; beta <- p[2]; d_al <- p[3]; al <- beta + d_al
  f_al <- p[4] / (1 + p[4]); f1 <- p[5] / (1 + p[5])
  tp1  <- 0.25 + 7.25 * (p[6] / (1 + p[6]))
  rt1  <- al + db1_fix; sh1 <- rt1 * tp1
  sh2  <- p[7]; db2 <- p[8]; rt2 <- al + db2
  db1_b <- d_al + db1_fix; db2_b <- d_al + db2
  coef1 <- (f_al * al) / CL_F; coef2 <- ((1 - f_al) * beta) / CL_F
  lg1_a <- sh1 * log(rt1 / db1_fix); lg1_b <- sh1 * log(rt1 / db1_b)
  lg2_a <- sh2 * log(rt2 / db2);     lg2_b <- sh2 * log(rt2 / db2_b)

  c_tot <- numeric(length(t_obs))
  for (m in 0:4) {
    sm  <- t_obs + m * tau
    pos <- sm > 0
    if (any(pos)) {
      sp <- sm[pos]
      p1a <- exp(pmin(pgamma(db1_fix * sp, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * sp,   500))
      p1b <- exp(pmin(pgamma(db1_b   * sp, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * sp, 500))
      p2a <- exp(pmin(pgamma(db2     * sp, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * sp,   500))
      p2b <- exp(pmin(pgamma(db2_b   * sp, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * sp, 500))
      c_tot[pos] <- c_tot[pos] + amt * (f1 * (coef1 * p1a + coef2 * p1b) + (1 - f1) * (coef1 * p2a + coef2 * p2b))
    }
  }
  s5 <- t_obs + 5 * tau
  den_a <- max(1 - exp(-al * tau), 1e-6)
  den_b <- max(1 - exp(-beta * tau), 1e-6)
  p1a_t <- exp(pmin(pgamma(db1_fix * s5, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * s5,   500)) / den_a
  p1b_t <- exp(pmin(pgamma(db1_b   * s5, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * s5, 500)) / den_b
  p2a_t <- exp(pmin(pgamma(db2     * s5, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * s5,   500)) / den_a
  p2b_t <- exp(pmin(pgamma(db2_b   * s5, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * s5, 500)) / den_b
  c_tot <- c_tot + amt * (f1 * (coef1 * p1a_t + coef2 * p1b_t) + (1 - f1) * (coef1 * p2a_t + coef2 * p2b_t))
  pmax(c_tot, 1e-6)
}

chol_safe <- function(M) {
  ev <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
  ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8)), nrow = nrow(M)) %*% t(ev$vectors)
}

# Load frozen Monolix S12 population parameters
load_s12_spec <- function(f_pop) {
  dp <- read_delim_auto(f_pop)
  pv <- setNames(num_safe(dp[[2]]), dp[[1]])
  p8 <- c("CL_F", "beta", "d_alpha", "u_fa", "u_f1", "u_t1", "sh2", "db2")
  pop8 <- setNames(vapply(paste0(p8, "_pop"), function(nm) pv[[nm]], numeric(1)), p8)
  om8  <- setNames(vapply(paste0("omega_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
  ga8  <- setNames(vapply(paste0("gamma_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
  idx_R <- which((om8 > 0) | (ga8 > 0))
  n_r   <- length(idx_R)
  Sig   <- diag(om8[idx_R]^2 + ga8[idx_R]^2, nrow = n_r, ncol = n_r)
  list(
    db1_fix      = 20,
    p8_names     = p8,
    pop8         = pop8,
    om8          = om8,
    ga8          = ga8,
    log_pop      = log(pop8),
    betas_cl     = pv[grep("^beta_CL_F_", names(pv))],
    a_err        = pv[["a"]],
    idx_R        = unname(idx_R),
    names_R      = names(idx_R),
    idx_ut1_in_R = which(names(idx_R) == "u_t1"),
    Sig          = Sig,
    Sig_inv      = solve(Sig),
    L_sig        = chol_safe(Sig),
    raw_table    = tibble(Parameter = dp[[1]], Estimate = round(num_safe(dp[[2]]), 4))
  )
}

get_lm_s12 <- function(rw, sp) {
  lm <- sp$log_pop; bc <- sp$betas_cl; add <- 0
  if ("beta_CL_F_PG_early_clean" %in% names(bc)) add <- add + bc[["beta_CL_F_PG_early_clean"]] * rw$PG_early_clean
  for (k in c(paste0("beta_CL_F_IND_clean_", rw$IND_clean),
              paste0("beta_CL_F_SEX_0_", rw$SEX_0),
              paste0("beta_CL_F_COT_ciclo_", rw$COT_ciclo))) {
    if (k %in% names(bc)) add <- add + bc[[k]]
  }
  lm[1] <- lm[1] + add
  unname(lm)
}
