# =============================================================================
# Predictive performance metrics, paired bootstrap/TOST, 3-class concordance
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (lines 218-304)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

# Predictive performance metrics with patient-clustered bootstrap 95% CIs
calc_reg_boot <- function(pred, ref, id_v, lbl, B = N_BOOT) {
  ok <- is.finite(pred) & is.finite(ref) & pred > 0 & ref > 0
  p <- pred[ok]; r <- ref[ok]; ids <- id_v[ok]
  pe <- (p - r) / r
  by_id <- split(seq_along(p), ids)
  np <- length(by_id)
  br <- rep(NA_real_, B); bo <- rep(NA_real_, B)
  if (np >= 2L) {
    set.seed(MASTER_SEED)
    for (b in seq_len(B)) {
      ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
      br[b] <- 100 * sqrt(mean(pe[ix]^2))
      bo[b] <- 100 * mean(abs(pe[ix]) > 0.20)
    }
  }
  rrmse_v <- 100 * sqrt(mean(pe^2))
  out20_v <- 100 * mean(abs(pe) > 0.20)
  bind_cols(lbl, tibble(
    n_occ      = length(p),
    n_pat      = np,
    n_fail     = sum(!ok),
    rho        = round(cor(p, r, method = "spearman"), 3),
    rMPE_pct   = round(100 * mean(pe), 2),
    rRMSE_pct  = round(rrmse_v, 2),
    rRMSE_IC95 = sprintf("%.2f [%.2f; %.2f]", rrmse_v, quantile(br, 0.025, na.rm = TRUE), quantile(br, 0.975, na.rm = TRUE)),
    MdAPE_pct  = round(100 * median(abs(pe)), 2),
    out20_pct  = round(out20_v, 1),
    out20_IC95 = sprintf("%.1f [%.1f; %.1f]", out20_v, quantile(bo, 0.025, na.rm = TRUE), quantile(bo, 0.975, na.rm = TRUE))
  ))
}

# Paired patient-clustered bootstrap differences + TOST equivalence (margins: +/- 2.5% rRMSE, +/- 5.0% out20)
boot_paired_tost <- function(p1, p2, ref, id_v, lbl, B = N_BOOT, eq_r = 2.5, eq_o = 5.0) {
  ok <- is.finite(p1) & is.finite(p2) & is.finite(ref) & p1 > 0 & p2 > 0 & ref > 0
  pe1 <- (p1[ok] - ref[ok]) / ref[ok]
  pe2 <- (p2[ok] - ref[ok]) / ref[ok]
  ids <- id_v[ok]
  by_id <- split(seq_along(pe1), ids)
  np <- length(by_id)
  dr <- numeric(B); do <- numeric(B); dm <- numeric(B)
  set.seed(MASTER_SEED)
  for (b in seq_len(B)) {
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    dr[b] <- 100 * (sqrt(mean(pe1[ix]^2)) - sqrt(mean(pe2[ix]^2)))
    do[b] <- 100 * (mean(abs(pe1[ix]) > 0.20) - mean(abs(pe2[ix]) > 0.20))
    dm[b] <- 100 * (median(abs(pe1[ix])) - median(abs(pe2[ix])))
  }
  d_r <- 100 * (sqrt(mean(pe1^2)) - sqrt(mean(pe2^2)))
  d_o <- 100 * (mean(abs(pe1) > 0.20) - mean(abs(pe2) > 0.20))
  d_m <- 100 * (median(abs(pe1)) - median(abs(pe2)))
  ci95_r <- quantile(dr, c(0.025, 0.975)); ci90_r <- quantile(dr, c(0.05, 0.95))
  ci95_o <- quantile(do, c(0.025, 0.975)); ci90_o <- quantile(do, c(0.05, 0.95))
  ci95_m <- quantile(dm, c(0.025, 0.975))

  bind_cols(lbl, tibble(
    n_occ             = length(pe1),
    n_pat             = np,
    Diff_rRMSE_IC95   = sprintf("%.2f [%.2f; %.2f]", d_r, ci95_r[1], ci95_r[2]),
    TOST_rRMSE_2.5    = ifelse(ci90_r[1] > -eq_r & ci90_r[2] < eq_r, "Equivalent", "Equivalence_not_demonstrated"),
    Diff_out20_IC95   = sprintf("%.1f [%.1f; %.1f]", d_o, ci95_o[1], ci95_o[2]),
    TOST_out20_5.0    = ifelse(ci90_o[1] > -eq_o & ci90_o[2] < eq_o, "Equivalent", "Equivalence_not_demonstrated"),
    Diff_MdAPE_IC95   = sprintf("%.2f [%.2f; %.2f]", d_m, ci95_m[1], ci95_m[2])
  ))
}

# Three-class clinical concordance (<30, 30-60, >60 mg.h/L) and binary metrics
calc_3class_metrics <- function(pred, ref, lbl) {
  ok <- is.finite(pred) & is.finite(ref) & pred > 0 & ref > 0
  p <- pred[ok]; r <- ref[ok]
  cls <- function(x) factor(ifelse(x < 30, "<30", ifelse(x <= 60, "30-60", ">60")), levels = c("<30", "30-60", ">60"))
  M <- as.matrix(table(Pred = cls(p), Ref = cls(r)))
  N <- sum(M); Po <- M / N; Pe <- outer(rowSums(Po), colSums(Po))
  W <- matrix(c(1, 0.5, 0, 0.5, 1, 0.5, 0, 0.5, 1), 3, 3)
  kw <- (sum(W * Po) - sum(W * Pe)) / (1 - sum(W * Pe))
  n_maj <- M[1, 3] + M[3, 1]
  tp_u <- sum(p < 30 & r < 30); fn_u <- sum(p >= 30 & r < 30); tn_u <- sum(p >= 30 & r >= 30)
  bind_cols(lbl, tibble(
    n_occ          = N,
    Acc3_pct       = round(100 * sum(diag(M)) / N, 1),
    Weighted_Kappa = round(kw, 3),
    Err_Maj_pct    = round(100 * n_maj / N, 1),
    Err_Maj_CI95_hi = round(if (n_maj == 0) 300 / N else 100 * prop.test(n_maj, N)$conf.int[2], 1),
    Sens_lt30_pct  = round(100 * tp_u / max(tp_u + fn_u, 1), 1),
    NPV_lt30_pct   = round(100 * tn_u / max(tn_u + fn_u, 1), 1)
  ))
}
