# =============================================================================
# Non-compartmental reference AUC engine
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (lines 141-216)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

# Non-compartmental AUC engine (primary log-down closed at C0, linear, observed AUC0-8h, no-C0 exponential tail)
calc_nca_all <- function(t_v, c_v, ii = 12) {
  o <- order(t_v)
  t_v <- t_v[o]
  c_v <- c_v[o]
  # Average duplicate timestamps if present
  if (any(duplicated(t_v))) {
    u_t <- unique(t_v)
    c_v <- vapply(u_t, function(tt) mean(c_v[t_v == tt]), numeric(1))
    t_v <- u_t
  }
  has_c0 <- any(abs(t_v) <= 1e-4)

  # 1) Strictly observed AUC0-8h without extrapolation (requires T0 <= 0.25h and T8 in [7.75, 8.25]h)
  i0 <- which(t_v <= 0.25)
  i8 <- which(abs(t_v - 8) <= 0.25)
  auc_0_8 <- NA_real_
  if (length(i0) > 0 && length(i8) > 0) {
    idx_seg <- seq(i0[1], i8[which.min(abs(t_v[i8] - 8))])
    ts <- t_v[idx_seg]
    cs <- c_v[idx_seg]
    if (ts[1] > 0) ts[1] <- 0
    dt <- diff(ts); c1 <- cs[-length(cs)]; c2 <- cs[-1]
    slin <- 0.5 * dt * (c1 + c2)
    sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
    auc_0_8 <- sum(sld)
  }

  # Truncate/interpolate at 12h if last sample > 12h
  t_w <- t_v; c_w <- c_v
  if (max(t_w) > ii + 1e-4) {
    i_hi <- which(t_w > ii + 1e-4)[1]
    i_lo <- i_hi - 1L
    c_12 <- exp(log(c_w[i_lo]) + (log(c_w[i_hi]) - log(c_w[i_lo])) * (ii - t_w[i_lo]) / (t_w[i_hi] - t_w[i_lo]))
    t_w <- c(t_w[seq_len(i_lo)], ii)
    c_w <- c(c_w[seq_len(i_lo)], c_12)
  }
  t_last <- max(t_w)
  c_last <- c_w[length(c_w)]
  c0_v   <- if (has_c0) c_w[1] else c_last

  # 2) Primary periodic steady-state closure onto C0 at t = 12h
  tc <- t_w; cc <- c_w
  if (!has_c0) { tc <- c(0, tc); cc <- c(c0_v, cc) }
  if (t_last < ii - 1e-4) { tc <- c(tc, ii); cc <- c(cc, c0_v) }
  dt <- diff(tc); c1 <- cc[-length(cc)]; c2 <- cc[-1]
  slin <- 0.5 * dt * (c1 + c2)
  sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
  auc_ld  <- sum(sld)
  auc_lin <- sum(slin)

  # 3) Alternative reference without C0 closure (terminal exponential extrapolation from t_last)
  tn <- t_w; cn <- c_w
  if (!has_c0) { tn <- c(0, tn); cn <- c(cn[1], cn) }
  dtn <- diff(tn); c1n <- cn[-length(cn)]; c2n <- cn[-1]
  slin_n <- 0.5 * dtn * (c1n + c2n)
  sld_n  <- ifelse(c2n < c1n & c1n > 0 & c2n > 0, dtn * (c1n - c2n) / log(c1n / c2n), slin_n)
  auc_obs_last <- sum(sld_n)
  if (t_last < ii - 1e-4) {
    ke_use <- 0.095
    n_p <- length(t_v)
    if (n_p >= 2 && t_v[n_p - 1] >= 4 && c_v[n_p] < c_v[n_p - 1] && c_v[n_p] > 0) {
      ke_emp <- log(c_v[n_p - 1] / c_v[n_p]) / (t_v[n_p] - t_v[n_p - 1])
      if (is.finite(ke_emp)) ke_use <- min(max(ke_emp, 0.04), 0.25)
    }
    auc_noc0 <- auc_obs_last + (c_last / ke_use) * (1 - exp(-ke_use * (ii - t_last)))
  } else {
    auc_noc0 <- auc_obs_last
  }

  tibble(
    AUC_logdown = auc_ld, AUC_lin = auc_lin,
    AUC_0_8_obs = auc_0_8, AUC_12_noC0_tail = auc_noc0,
    t_last = t_last, has_c0 = has_c0
  )
}
