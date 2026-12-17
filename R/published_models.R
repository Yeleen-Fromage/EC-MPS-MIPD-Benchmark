# =============================================================================
# MAP-BE with the three published, non-recalibrated EC-MPS models
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 4.2, lines 1131-1246)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

cc_2cpt_ss <- function(t_obs, dose, CL, VC, Q, VP, KA, TLAG, tau = 12) {
  k10 <- CL / VC; k12 <- Q / VC; k21 <- Q / VP
  s_k <- k10 + k12 + k21; p_k <- k10 * k21
  disc <- sqrt(max(s_k^2 - 4 * p_k, 1e-12))
  al <- 0.5 * (s_k + disc); be <- 0.5 * (s_k - disc)
  if (be <= 1e-8 || al <= be) return(rep(NA_real_, length(t_obs)))
  if (abs(KA - al) < 1e-4) KA <- al * 1.0002
  if (abs(KA - be) < 1e-4) KA <- be * 1.0002
  A <- (k21 - al) / ((KA - al) * (be - al))
  B <- (k21 - be) / ((KA - be) * (al - be))
  C <- -(A + B)
  s0 <- (t_obs - TLAG) %% tau
  cc <- (dose * KA / VC) * (A * exp(-al * s0) / max(1 - exp(-al * tau), 1e-7) +
                            B * exp(-be * s0) / max(1 - exp(-be * tau), 1e-7) +
                            C * exp(-KA * s0) / max(1 - exp(-KA * tau), 1e-7))
  pmax(cc, 1e-6)
}

fit_map_winter <- function(t_obs, y_obs, cens_obs, amt, sigma_log = 0.40) {
  om_v <- c(0.1521, 0.693, 0.475, 3.219, 1.5, 0.16); sd_v <- sqrt(om_v)
  lb <- pmax(-4 * sd_v, -6); ub <- pmin(4 * sd_v, 6)
  tv_alag <- c(0.95, 1.88, 4.83); p_mix <- c(0.51, 0.32, 0.17)
  log_y <- log(pmax(y_obs, 1e-12)); has_c <- any(cens_obs == 1L)
  best_val <- Inf; best_cl <- 16.0
  for (m in 1:3) {
    alag_base <- tv_alag[m]; pen_mix <- -2 * log(p_mix[m])
    obj_m <- function(eta) {
      cc <- cc_2cpt_ss(t_obs, amt, 16 * exp(eta[1]), 40 * exp(eta[2]), 22 * exp(eta[3]),
                       518 * exp(eta[4]), 3 * exp(eta[5]), alag_base * exp(eta[6]), tau = 12)
      if (any(!is.finite(cc))) return(1e12)
      ll_o <- if (has_c) ifelse(cens_obs == 1L, -2 * pnorm((log_y - log(cc)) / sigma_log, log.p = TRUE), ((log_y - log(cc)) / sigma_log)^2)
              else ((log_y - log(cc)) / sigma_log)^2
      val <- sum(ll_o) + sum((eta^2) / om_v) + pen_mix
      if (!is.finite(val)) 1e12 else val
    }
    for (e6_0 in c(0.0, -0.5, 0.5)) {
      opt <- tryCatch({ f1 <- nlminb(c(0, 0, 0, 0, 0, e6_0), obj_m, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120)); list(par = f1$par, value = f1$objective) },
                      error = function(e) { f2 <- optim(c(0, 0, 0, 0, 0, e6_0), obj_m, method = "L-BFGS-B", lower = lb, upper = ub); list(par = f2$par, value = f2$value) })
      if (is.finite(opt$value) && opt$value < best_val) { best_val <- opt$value; best_cl <- 16 * exp(opt$par[1]) }
    }
  }
  amt / best_cl
}

fit_map_chen <- function(t_obs, y_obs, cens_obs, amt_ecmps, ciclo_bin) {
  cic <- if (is.na(ciclo_bin)) 1.0 else as.numeric(ciclo_bin)
  dose_mpa <- 0.936 * amt_ecmps
  cl_pop   <- 9.7 * exp(0.33 * cic)
  om_v     <- c(0.17331, 0.62321, 0.35791, 1.25173, 0.42241, 0.04601); sd_v <- sqrt(om_v)
  lb <- pmax(-4 * sd_v, -6); ub <- pmin(4 * sd_v, 6)
  sigma_log <- sqrt(log(1 + 0.541^2))
  log_y <- log(pmax(y_obs, 1e-12)); has_c <- any(cens_obs == 1L)
  obj_c <- function(eta) {
    cc <- cc_2cpt_ss(t_obs, dose_mpa, cl_pop * exp(eta[1]), 30.8 * exp(eta[2]), 24.0 * exp(eta[3]),
                     682 * exp(eta[4]), 0.80 * exp(eta[5]), 0.88 * exp(eta[6]), tau = 12)
    if (any(!is.finite(cc))) return(1e12)
    ll_o <- if (has_c) ifelse(cens_obs == 1L, -2 * pnorm((log_y - log(cc)) / sigma_log, log.p = TRUE), ((log_y - log(cc)) / sigma_log)^2)
            else ((log_y - log(cc)) / sigma_log)^2
    val <- sum(ll_o) + sum((eta^2) / om_v)
    if (!is.finite(val)) 1e12 else val
  }
  best_val <- Inf; best_cl <- cl_pop
  for (e1_0 in c(0.0, -0.4, 0.4)) {
    opt <- tryCatch({ f1 <- nlminb(c(e1_0, 0, 0, 0, 0, 0), obj_c, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120)); list(par = f1$par, value = f1$objective) },
                    error = function(e) { f2 <- optim(c(e1_0, 0, 0, 0, 0, 0), obj_c, method = "L-BFGS-B", lower = lb, upper = ub); list(par = f2$par, value = f2$value) })
    if (is.finite(opt$value) && opt$value < best_val) { best_val <- opt$value; best_cl <- cl_pop * exp(opt$par[1]) }
  }
  dose_mpa / best_cl
}

integrale_gamma_scalar <- function(T_h, a, b, alpha) {
  d <- b - alpha
  if (!is.finite(a) || !is.finite(b) || !is.finite(alpha) || a <= 0 || alpha <= 0 || d <= 0.1) return(NA_real_)
  terme_cdf <- pgamma(b * T_h, shape = a, rate = 1)
  log_fin   <- a * log(b / d) - alpha * T_h + pgamma(d * T_h, shape = a, rate = 1, log.p = TRUE)
  if (!is.finite(log_fin) || log_fin > 500) return(NA_real_)
  max((terme_cdf - exp(log_fin)) / alpha, 0)
}

fit_map_fromage <- function(t_obs, y_obs, cens_obs, amt, ind_raw) {
  beta_b2 <- if (is.na(ind_raw)) 0.0 else if (ind_raw == "3") 0.59 else if (ind_raw == "4") -0.17 else 0.0
  b2_pop  <- 95.69 * exp(beta_b2)
  om_v <- c(0.49^2, 0.92^2 + 1.08^2, 0.52^2, 0.12^2, 0.44^2); sd_v <- sqrt(om_v)
  lb <- pmax(-4 * sd_v, -5.5); ub <- pmin(4 * sd_v, 5.5)
  sigma_add <- 1.38; has_c <- any(cens_obs == 1L)
  obj_f <- function(eta) {
    C0 <- 2.21 * exp(eta[1]); b1 <- 418.42 * exp(eta[2]); b2 <- b2_pop * exp(eta[3])
    FAIV <- 7.87 * exp(eta[4]); alpha <- 1.81 * exp(eta[5])
    d1 <- b1 - alpha; d2 <- b2 - alpha
    if (d1 <= 0.2 || d2 <= 0.2 || alpha <= 1e-4) return(1e12)
    cc <- rep(C0, length(t_obs)); pos <- t_obs > 0
    if (any(pos)) {
      tp <- t_obs[pos]
      l1 <- pgamma(d1 * tp, shape = 1280.97, rate = 1, log.p = TRUE) + 1280.97 * log(b1 / d1) - alpha * tp
      l2 <- pgamma(d2 * tp, shape = 395.34,  rate = 1, log.p = TRUE) + 395.34  * log(b2 / d2) - alpha * tp
      if (any(!is.finite(l1)) || any(!is.finite(l2)) || any(l1 > 500) || any(l2 > 500)) return(1e12)
      cc[pos] <- C0 + (FAIV * amt / 100) * (0.79 * exp(l1) + 0.21 * exp(l2))
    }
    ll_o <- if (has_c) ifelse(cens_obs == 1L, -2 * pnorm((y_obs - cc) / sigma_add, log.p = TRUE), ((y_obs - cc) / sigma_add)^2)
            else ((y_obs - cc) / sigma_add)^2
    val <- sum(ll_o) + sum((eta^2) / om_v)
    if (!is.finite(val)) 1e12 else val
  }
  best_val <- Inf; best_eta <- numeric(5)
  for (e2_0 in c(-1.5, 0.0, 1.5)) {
    opt <- tryCatch({ f1 <- nlminb(c(0, e2_0, 0, 0, 0), obj_f, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120)); list(par = f1$par, value = f1$objective) },
                    error = function(e) { f2 <- optim(c(0, e2_0, 0, 0, 0), obj_f, method = "L-BFGS-B", lower = lb, upper = ub); list(par = f2$par, value = f2$value) })
    if (is.finite(opt$value) && opt$value < best_val) { best_val <- opt$value; best_eta <- opt$par }
  }
  C0 <- 2.21 * exp(best_eta[1]); b1 <- 418.42 * exp(best_eta[2]); b2 <- b2_pop * exp(best_eta[3])
  FAIV <- 7.87 * exp(best_eta[4]); alpha <- 1.81 * exp(best_eta[5])
  i1 <- integrale_gamma_scalar(12, 1280.97, b1, alpha)
  i2 <- integrale_gamma_scalar(12, 395.34,  b2, alpha)
  if (!is.finite(i1) || !is.finite(i2)) return(NA_real_)
  12 * C0 + (FAIV * amt / 100) * (0.79 * i1 + 0.21 * i2)
}
