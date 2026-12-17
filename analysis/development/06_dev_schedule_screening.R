# =============================================================================
# 06_dev_schedule_screening - Development screening of candidate sampling schedules
# -----------------------------------------------------------------------------
# Screening of 36 candidate 4-sample schedules under S12 on the development set
# (IPRED + 10% noise, then refinement on observed concentrations), which led to the
# schedules frozen before any evaluation on held-out patients.
# Source: myfo_nov_26_nouveau_modele.Rmd, chunk "36 SCHEMAS CANDIDATS A 4 POINTS"
# This is a verbatim port of the original notebook chunk. Only input/output
# paths were adapted (lines marked "[ported: ...]"); outputs are written to the
# run folder. The code runs inside local() so that its helper functions cannot
# mask the shared library used by the main evaluation scripts.
# =============================================================================
source("analysis/00_setup.R")
if (!isTRUE(RUN_DEV_SCHEDULES)) {
  message("RUN_DEV_SCHEDULES = FALSE in config/config.R: 06_dev_schedule_screening skipped.")
} else {
  log_con <- start_log("06_dev_schedule_screening")
  tryCatch(local({
library(tidyverse)
library(parallel)

# ============================================================
# 0. CHEMINS ET PARAMETRES
# ============================================================
dossier_etape4 <- DIR_WORK   # [ported: path adapted]
dossier_etape5b <- file.path(DIR_DEV, "schedule_screening")   # [ported: path adapted]
if (!dir.exists(dossier_etape5b)) dir.create(dossier_etape5b, recursive = TRUE)

nom_mod <- "S12_omB060_monoErr"
n_cores <- max(1L, min(detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
if (!is.finite(n_cores) || n_cores < 1L) n_cores <- 2L

lire_mlx <- function(fichier) {
  lignes <- readLines(fichier, n = 5, warn = FALSE)
  seps   <- c(",", ";", "\t")
  sep    <- seps[which.max(str_count(lignes[1], fixed(seps)))]
  df_out <- read_delim(fichier, delim = sep, col_types = cols(.default = "c"),
                       trim_ws = TRUE, show_col_types = FALSE)
  names(df_out) <- sub("^\ufeff", "", gsub("\\s+", "", names(df_out)))
  df_out
}

num_safe <- function(x) {
  if (is.numeric(x)) x else suppressWarnings(as.numeric(str_replace(as.character(x), ",", ".")))
}

trouver_col <- function(noms, candidats) {
  idx <- match(tolower(candidats), tolower(noms))
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) NA_character_ else noms[idx[1]]
}

afficher_bloc <- function(df, titre) {
  options(width = 250)
  cat("\n============================================================\n")
  cat(titre, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}

# ============================================================
# 1. CHARGEMENT DES n = 806 PROFILS RICHES ET EXTRACTION DE S12
# ============================================================
df_v4 <- lire_mlx(F_TRAIN_V4)   # [ported: path adapted]

obs_all <- df_v4 %>%
  mutate(
    ID = num_safe(ID), OCC = num_safe(OCC), TIME = num_safe(TIME),
    DV = num_safe(DV), MDV = num_safe(MDV),
    CENS = as.integer(trimws(as.character(CENS)) == "1")
  ) %>%
  filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0, TIME <= 12.25) %>%
  mutate(DV_eff = ifelse(CENS == 1L, DV / 2, DV))

occ_riches <- obs_all %>%
  group_by(ID, OCC) %>%
  summarise(n_pts = n(), t_last = max(TIME), .groups = "drop") %>%
  filter(n_pts >= 6, t_last >= 6)

calc_auc_fenetre <- function(t_v, c_v, T_cut) {
  if (!any(abs(t_v) <= 1e-4) || max(t_v) < T_cut - 0.25) return(NA_real_)
  idx <- which(t_v <= T_cut + 1e-4)
  tf <- t_v[idx]; cf <- c_v[idx]
  if (max(tf) < T_cut - 1e-3) {
    i_hi <- which(t_v > T_cut + 1e-4)[1]
    if (!is.na(i_hi)) {
      i_lo <- max(idx)
      c_at <- c_v[i_lo] + (c_v[i_hi] - c_v[i_lo]) * (T_cut - t_v[i_lo]) / (t_v[i_hi] - t_v[i_lo])
      tf <- c(tf, T_cut); cf <- c(cf, c_at)
    }
  }
  if (max(tf) < T_cut - 0.25) return(NA_real_)
  dt <- diff(tf); a <- cf[-length(cf)]; b <- cf[-1]
  sl <- 0.5 * dt * (a + b)
  sum(ifelse(b < a & a > 0 & b > 0, dt * (a - b) / log(a / b), sl))
}

calc_nca_5b <- function(t_v, c_v, ii = 12) {
  o <- order(t_v); t_v <- t_v[o]; c_v <- c_v[o]
  has_c0 <- any(abs(t_v) <= 1e-4); t_last <- max(t_v)
  auc_08 <- calc_auc_fenetre(t_v, c_v, 8)
  c0_v <- if (has_c0) c_v[1] else c_v[length(c_v)]
  tc <- t_v; cc <- c_v
  if (!has_c0) { tc <- c(0, tc); cc <- c(c0_v, cc) }
  if (t_last < ii - 1e-4) { tc <- c(tc, ii); cc <- c(cc, c0_v) }
  dt <- diff(tc); c1 <- cc[-length(cc)]; c2 <- cc[-1]
  slin <- 0.5 * dt * (c1 + c2)
  sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
  tibble(AUC_logdown = sum(sld), AUC_lin = sum(slin), AUC_08_obs = auc_08,
         t_last = t_last, has_c0 = has_c0, profil_complet = has_c0 & t_last > 9)
}

meta_occ <- df_v4 %>%
  mutate(ID = num_safe(ID), OCC = num_safe(OCC), AMT_n = num_safe(AMT)) %>%
  group_by(ID, OCC) %>%
  summarise(
    AMT_dose       = first(AMT_n[!is.na(AMT_n) & AMT_n > 0]),
    PG_early_clean = first(num_safe(PG_early_clean)),
    IND_clean      = first(trimws(as.character(IND_clean))),
    SEX_0          = first(trimws(as.character(SEX_0))),
    COT_ciclo      = first(trimws(as.character(COT_ciclo))),
    .groups        = "drop"
  )

res_806 <- obs_all %>%
  semi_join(occ_riches, by = c("ID", "OCC")) %>%
  group_by(ID, OCC) %>% reframe(calc_nca_5b(TIME, DV_eff, ii = 12)) %>%
  left_join(meta_occ, by = c("ID", "OCC")) %>%
  filter(!is.na(AMT_dose), AUC_logdown > 0)

obs_806 <- obs_all %>% semi_join(res_806, by = c("ID", "OCC"))
obs_by_occ <- obs_806 %>% mutate(key = paste(ID, OCC, sep = "_")) %>%
  group_split(key) %>% setNames(map_chr(., ~ .x$key[1]))

chol_safe <- function(M) {
  ev <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
  ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8)), nrow = nrow(M)) %*% t(ev$vectors)
}

dir_m <- dirname(F_S12_POP)   # [ported: path adapted]
dp    <- lire_mlx(file.path(dir_m, "populationParameters.txt"))
pv    <- setNames(num_safe(dp[[2]]), dp[[1]])

p8   <- c("CL_F", "beta", "d_alpha", "u_fa", "u_f1", "u_t1", "sh2", "db2")
pop8 <- setNames(vapply(paste0(p8, "_pop"), function(nm) pv[[nm]], numeric(1)), p8)
om8  <- setNames(vapply(paste0("omega_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
ga8  <- setNames(vapply(paste0("gamma_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)

idx_R <- which((om8 > 0) | (ga8 > 0))
n_r   <- length(idx_R)
Sig   <- diag(om8[idx_R]^2 + ga8[idx_R]^2, nrow = n_r, ncol = n_r)

sp <- list(
  nom = nom_mod, db1_fix = 20, log_pop = log(pop8),
  betas_cl = pv[grep("^beta_CL_F_", names(pv))], a_err = pv[["a"]],
  idx_R = unname(idx_R), idx_ut1_in_R = which(names(idx_R) == "u_t1"),
  Sig_tot = Sig, Sig_inv = solve(Sig), L_sig = chol_safe(Sig)
)

get_lm_mono <- function(rw, sp) {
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

# ============================================================
# 2. MOTEUR ANALYTIQUE S12 + GENERATION DES IPRED ET IPRED+10% (LOQ = 0.5)
# ============================================================
integrale_conv_gamma_vec <- function(T_h, a, b, alpha) {
  n <- length(a); if (length(T_h) == 1) T_h <- rep(T_h, n)
  out <- rep(0, n)
  ok <- is.finite(T_h) & T_h > 0 & is.finite(a) & is.finite(b) & is.finite(alpha) & a > 0 & alpha > 0 & b > alpha
  if (any(ok)) {
    To <- T_h[ok]; ao <- a[ok]; bo <- b[ok]; alo <- alpha[ok]
    terme_cdf <- pgamma(bo * To, shape = ao, rate = 1)
    log_fin   <- ao * log(bo / (bo - alo)) - alo * To + pgamma((bo - alo) * To, shape = ao, rate = 1, log.p = TRUE)
    out[ok]   <- pmax((terme_cdf - exp(log_fin)) / alo, 0)
  }
  out
}

integrale_superpos_T <- function(T_h, sh, rt, lam, tau = 12) {
  i0 <- integrale_conv_gamma_vec(T_h, sh, rt, lam)
  i1 <- integrale_conv_gamma_vec(T_h + tau, sh, rt, lam) - integrale_conv_gamma_vec(tau, sh, rt, lam)
  it <- exp(pmin(sh * log(rt / (rt - lam)) - 2 * lam * tau, 500)) *
    (1 - exp(-lam * T_h)) / (lam * pmax(1 - exp(-lam * tau), 1e-8))
  i0 + pmax(i1 + it, 0)
}

cc_sup_mono_t <- function(tj, pm, amt, db1_fix = 20, tau = 12) {
  CL_F <- pm[, 1]; beta <- pm[, 2]; d_al <- pm[, 3]; al <- beta + d_al
  f_al <- pm[, 4] / (1 + pm[, 4]); f1 <- pm[, 5] / (1 + pm[, 5])
  tp1  <- 0.25 + 7.25 * (pm[, 6] / (1 + pm[, 6]))
  rt1  <- al + db1_fix; sh1 <- rt1 * tp1
  sh2  <- pm[, 7]; db2 <- pm[, 8]; rt2 <- al + db2
  db1_b <- d_al + db1_fix; db2_b <- d_al + db2
  coef1 <- (f_al * al) / CL_F; coef2 <- ((1 - f_al) * beta) / CL_F
  lg1_a <- sh1 * log(rt1 / db1_fix); lg1_b <- sh1 * log(rt1 / db1_b)
  lg2_a <- sh2 * log(rt2 / db2);     lg2_b <- sh2 * log(rt2 / db2_b)
  if (tj > 0) {
    p1a_0 <- exp(pgamma(db1_fix * tj, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * tj)
    p1b_0 <- exp(pgamma(db1_b   * tj, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * tj)
    p2a_0 <- exp(pgamma(db2     * tj, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * tj)
    p2b_0 <- exp(pgamma(db2_b   * tj, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * tj)
    c_cur <- amt * (f1 * (coef1 * p1a_0 + coef2 * p1b_0) + (1 - f1) * (coef1 * p2a_0 + coef2 * p2b_0))
  } else c_cur <- numeric(nrow(pm))
  s1 <- tj + tau; s2 <- tj + 2 * tau
  den_a <- pmax(1 - exp(-al * tau), 1e-6); den_b <- pmax(1 - exp(-beta * tau), 1e-6)
  p1a_1 <- exp(pgamma(db1_fix * s1, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * s1)
  p1b_1 <- exp(pgamma(db1_b   * s1, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * s1)
  p2a_1 <- exp(pgamma(db2     * s1, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * s1)
  p2b_1 <- exp(pgamma(db2_b   * s1, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * s1)
  p1a_t <- exp(pmin(lg1_a - al * s2,   500)) / den_a
  p1b_t <- exp(pmin(lg1_b - beta * s2, 500)) / den_b
  p2a_t <- exp(pmin(lg2_a - al * s2,   500)) / den_a
  p2b_t <- exp(pmin(lg2_b - beta * s2, 500)) / den_b
  c_prev <- amt * (f1 * (coef1 * (p1a_1 + p1a_t) + coef2 * (p1b_1 + p1b_t)) +
                   (1 - f1) * (coef1 * (p2a_1 + p2a_t) + coef2 * (p2b_1 + p2b_t)))
  pmax(c_cur + c_prev, 1e-6)
}

# Extraction des parametres individuels Monolix de S12 pour generer les IPRED sur la grille complete
ir <- lire_mlx(file.path(dir_m, "IndividualParameters", "estimatedIndividualParameters.txt"))
gp <- function(p) num_safe(ir[[trouver_col(names(ir), paste0(p, c("_mode", "_SAEM", "")))]])

ind_df <- tibble(
  ID = num_safe(ir[[trouver_col(names(ir), c("id", "#id"))]]),
  OCC = num_safe(ir[[trouver_col(names(ir), c("occ"))]]),
  CL_F = gp("CL_F"), beta = gp("beta"), d_alpha = gp("d_alpha"), u_fa = gp("u_fa"),
  u_f1 = gp("u_f1"), u_t1 = gp("u_t1"), sh2 = gp("sh2"), db2 = gp("db2")
)

df_m <- res_806 %>% inner_join(ind_df, by = c("ID", "OCC"))
pm_ind <- as.matrix(df_m[, p8])
t_grid <- c(0, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8)

IPRED_mat <- matrix(NA_real_, nrow = nrow(df_m), ncol = length(t_grid))
colnames(IPRED_mat) <- as.character(t_grid)
for (j in seq_along(t_grid)) {
  IPRED_mat[, j] <- cc_sup_mono_t(t_grid[j], pm_ind, df_m$AMT_dose, db1_fix = 20, tau = 12)
}

# Bruit analytique realiste de 10% (aleas communs par temps pour comparaisons appariees propres) + LOQ 0.5 mg/L
set.seed(2026)
E_noise <- matrix(rnorm(length(IPRED_mat)), nrow = nrow(df_m), ncol = length(t_grid))
IPRED_n10_raw  <- pmax(IPRED_mat * exp(0.10 * E_noise), 1e-4)
CENS_n10_mat   <- ifelse(IPRED_n10_raw < 0.5, 1L, 0L)
IPRED_n10_mat  <- ifelse(CENS_n10_mat == 1L, 0.5, IPRED_n10_raw)
CENS_pur_mat   <- ifelse(IPRED_mat < 0.5, 1L, 0L)
IPRED_pur_mat  <- ifelse(CENS_pur_mat == 1L, 0.5, IPRED_mat)

lm_all <- lapply(seq_len(nrow(df_m)), function(k) get_lm_mono(df_m[k, ], sp))

# Solveur Full Bayesian Student-t Unimodal exact
fit_fb_unimodal <- function(t_obs, y_obs, cens_obs, log_mu, amt, sp, T1, T2,
                            calc_auc8 = FALSE, fast_map = TRUE, df_t = 5) {
  idx_R <- sp$idx_R; idx_ut1 <- sp$idx_ut1_in_R; Sig_inv <- sp$Sig_inv; L_sig <- sp$L_sig
  db1_fix <- sp$db1_fix; a_use <- sp$a_err
  log_y <- log(pmax(y_obs, 1e-12)); has_cens <- any(cens_obs == 1L)
  n_t <- length(t_obs); n_r <- length(idx_R); tau <- 12

  obj_fn <- function(eta) {
    lp <- log_mu; lp[idx_R] <- lp[idx_R] + eta; p <- exp(lp)
    CL_F <- p[1]; beta <- p[2]; d_al <- p[3]; al <- beta + d_al
    f_al <- p[4] / (1 + p[4]); f1 <- p[5] / (1 + p[5])
    tp1  <- 0.25 + 7.25 * (p[6] / (1 + p[6]))
    rt1  <- al + db1_fix; sh1 <- rt1 * tp1; sh2 <- p[7]; db2 <- p[8]; rt2 <- al + db2
    db1_b <- d_al + db1_fix; db2_b <- d_al + db2
    coef1 <- (f_al * al) / CL_F; coef2 <- ((1 - f_al) * beta) / CL_F
    lg1_a <- sh1 * log(rt1 / db1_fix); lg1_b <- sh1 * log(rt1 / db1_b)
    lg2_a <- sh2 * log(rt2 / db2);     lg2_b <- sh2 * log(rt2 / db2_b)
    pos <- t_obs > 0; tp <- t_obs[pos]; c_cur <- numeric(n_t)
    if (length(tp) > 0) {
      p1a_0 <- exp(pgamma(db1_fix * tp, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * tp)
      p1b_0 <- exp(pgamma(db1_b   * tp, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * tp)
      p2a_0 <- exp(pgamma(db2     * tp, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * tp)
      p2b_0 <- exp(pgamma(db2_b   * tp, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * tp)
      c_cur[pos] <- amt * (f1 * (coef1 * p1a_0 + coef2 * p1b_0) + (1 - f1) * (coef1 * p2a_0 + coef2 * p2b_0))
    }
    s1 <- t_obs + tau; s2 <- t_obs + 2 * tau
    den_a <- max(1 - exp(-al * tau), 1e-6); den_b <- max(1 - exp(-beta * tau), 1e-6)
    p1a_1 <- exp(pgamma(db1_fix * s1, shape = sh1, rate = 1, log.p = TRUE) + lg1_a - al * s1)
    p1b_1 <- exp(pgamma(db1_b   * s1, shape = sh1, rate = 1, log.p = TRUE) + lg1_b - beta * s1)
    p2a_1 <- exp(pgamma(db2     * s1, shape = sh2, rate = 1, log.p = TRUE) + lg2_a - al * s1)
    p2b_1 <- exp(pgamma(db2_b   * s1, shape = sh2, rate = 1, log.p = TRUE) + lg2_b - beta * s1)
    p1a_t <- exp(pmin(lg1_a - al * s2, 500)) / den_a
    p1b_t <- exp(pmin(lg1_b - beta * s2, 500)) / den_b
    p2a_t <- exp(pmin(lg2_a - al * s2, 500)) / den_a
    p2b_t <- exp(pmin(lg2_b - beta * s2, 500)) / den_b
    c_prev <- amt * (f1 * (coef1 * (p1a_1 + p1a_t) + coef2 * (p1b_1 + p1b_t)) +
                     (1 - f1) * (coef1 * (p2a_1 + p2a_t) + coef2 * (p2b_1 + p2b_t)))
    cc <- pmax(c_cur + c_prev, 1e-6)
    if (any(!is.finite(cc))) return(1e12)
    ll_o <- if (has_cens) {
      ifelse(cens_obs == 1L, -2 * pnorm((log_y - log(cc)) / a_use, log.p = TRUE), ((log_y - log(cc)) / a_use)^2)
    } else ((log_y - log(cc)) / a_use)^2
    val <- sum(ll_o) + sum(eta * as.vector(Sig_inv %*% eta))
    if (!is.finite(val)) 1e12 else val
  }

  lb <- rep(-6, n_r); ub <- rep(6, n_r)
  grid_u <- seq(-2.5, 2.5, length.out = 7)
  gv     <- vapply(grid_u, function(u0) { e0 <- numeric(n_r); e0[idx_ut1] <- u0; obj_fn(e0) }, numeric(1))
  ord_g  <- order(gv)
  starts <- if (isTRUE(fast_map)) unique(c(0.0, grid_u[ord_g[1]])) else unique(c(0.0, grid_u[ord_g[1]], grid_u[ord_g[2]]))

  eta_map <- numeric(n_r); best_val <- Inf
  for (u0 in starts) {
    e0 <- numeric(n_r); e0[idx_ut1] <- u0
    opt <- tryCatch({
      f1 <- nlminb(e0, obj_fn, lower = lb, upper = ub, control = list(eval.max = 140, iter.max = 80, rel.tol = 1e-5))
      list(par = f1$par, value = f1$objective)
    }, error = function(e) {
      f2 <- optim(e0, obj_fn, method = "L-BFGS-B", lower = lb, upper = ub, control = list(maxit = 140))
      list(par = f2$par, value = f2$value)
    })
    if (is.finite(opt$value) && opt$value < best_val) { best_val <- opt$value; eta_map <- opt$par }
  }

  lp_m <- log_mu; lp_m[idx_R] <- lp_m[idx_R] + eta_map; pm_s <- exp(lp_m)
  auc12_map <- amt / pm_s[1]

  s1 <- 1.25; s2 <- 0.70
  eta_mat <- rbind((T1 %*% L_sig) * s1, sweep((T2 %*% L_sig) * s2, 2, eta_map, "+"))
  M_tot   <- nrow(eta_mat)
  Q0 <- rowSums((eta_mat %*% Sig_inv) * eta_mat)
  dm <- sweep(eta_mat, 2, eta_map, "-"); Qm <- rowSums((dm %*% Sig_inv) * dm)
  logp <- -0.5 * Q0
  l1 <- -n_r * log(s1) - 0.5 * (df_t + n_r) * log1p(Q0 / (df_t * s1^2))
  l2 <- -n_r * log(s2) - 0.5 * (df_t + n_r) * log1p(Qm / (df_t * s2^2))
  lmx <- pmax(l1, l2); logq <- lmx + log(0.5 * exp(l1 - lmx) + 0.5 * exp(l2 - lmx))

  lp_mat <- matrix(rep(log_mu, each = M_tot), nrow = M_tot)
  lp_mat[, idx_R] <- lp_mat[, idx_R] + eta_mat
  pm <- exp(lp_mat)

  loglik <- numeric(M_tot)
  for (j in seq_len(n_t)) {
    ccj <- cc_sup_mono_t(t_obs[j], pm, amt, db1_fix, tau = tau)
    z_j <- (log_y[j] - log(pmax(ccj, 1e-12))) / a_use
    loglik <- if (cens_obs[j] == 1L) loglik + pnorm(z_j, log.p = TRUE) else loglik - 0.5 * (z_j^2)
  }
  logw <- loglik + logp - logq
  logw[!is.finite(logw) | (apply(abs(eta_mat), 1, max) > 6.5)] <- -Inf
  if (all(!is.finite(logw))) return(c(auc12_med = auc12_map, auc8_med = NA_real_, ess = 1))

  w <- exp(logw - max(logw)); w <- w / sum(w); ess <- 1 / sum(w^2)
  auc12_v <- amt / pm[, 1]
  ok12 <- is.finite(auc12_v) & auc12_v > 0
  w12 <- w[ok12] / sum(w[ok12]); v12 <- auc12_v[ok12]; o12 <- order(v12)
  med12 <- v12[o12][which(cumsum(w12[o12]) >= 0.5)[1]]

  med8 <- NA_real_
  if (isTRUE(calc_auc8)) {
    keep_w <- which(w > 1e-5 & ok12)
    if (length(keep_w) < 20) keep_w <- order(w, decreasing = TRUE)[seq_len(min(100, M_tot))]
    pm_k <- pm[keep_w, , drop = FALSE]; wk <- w[keep_w] / sum(w[keep_w])
    al_k <- pm_k[, 2] + pm_k[, 3]; fa_k <- pm_k[, 4] / (1 + pm_k[, 4]); f1_k <- pm_k[, 5] / (1 + pm_k[, 5])
    rt1_k <- al_k + db1_fix; sh1_k <- rt1_k * (0.25 + 7.25 * (pm_k[, 6] / (1 + pm_k[, 6])))
    rt2_k <- al_k + pm_k[, 8]; sh2_k <- pm_k[, 7]
    c1_k <- (fa_k * al_k) / pm_k[, 1]; c2_k <- ((1 - fa_k) * pm_k[, 2]) / pm_k[, 1]
    auc8_v <- amt * (
      f1_k       * (c1_k * integrale_superpos_T(8, sh1_k, rt1_k, al_k) + c2_k * integrale_superpos_T(8, sh1_k, rt1_k, pm_k[, 2])) +
      (1 - f1_k) * (c1_k * integrale_superpos_T(8, sh2_k, rt2_k, al_k) + c2_k * integrale_superpos_T(8, sh2_k, rt2_k, pm_k[, 2]))
    )
    ok8 <- is.finite(auc8_v) & auc8_v > 0
    if (any(ok8)) { w8 <- wk[ok8] / sum(wk[ok8]); v8 <- auc8_v[ok8]; o8 <- order(v8); med8 <- v8[o8][which(cumsum(w8[o8]) >= 0.5)[1]] }
  }
  c(auc12_med = med12, auc8_med = med8, ess = ess)
}

calc_met <- function(pred, ref, label_tbl) {
  ok <- is.finite(pred) & is.finite(ref) & ref > 0
  p <- pred[ok]; r <- ref[ok]; pe <- (p - r) / r
  bind_cols(label_tbl, tibble(
    n = length(p), rho = round(cor(p, r, method = "spearman"), 3),
    rMPE_pct = round(mean(pe) * 100, 2), rRMSE_pct = round(sqrt(mean(pe^2)) * 100, 2),
    MdPE_pct = round(median(pe) * 100, 2), MdAPE_pct = round(median(abs(pe)) * 100, 2),
    out15_pct = round(mean(abs(pe) > 0.15) * 100, 1), out20_pct = round(mean(abs(pe) > 0.20) * 100, 1)
  ))
}

# ============================================================
# 3. DEFINITION DES 36 SCHEMAS CANDIDATS A 4 POINTS (3 FAMILLES)
# ============================================================
candidats <- list(
  # Famille A : 0-6h avec T0 impose (20 schemas)
  list(fam = "A_0-6h_T0", nom = "0-0.5-2-6h",   t = c(0, 0.5, 2, 6)),
  list(fam = "A_0-6h_T0", nom = "0-0.5-3-6h",   t = c(0, 0.5, 3, 6)),
  list(fam = "A_0-6h_T0", nom = "0-0.5-4-6h",   t = c(0, 0.5, 4, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1-2-6h",     t = c(0, 1, 2, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1-3-6h",     t = c(0, 1, 3, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1-4-6h",     t = c(0, 1, 4, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1-5-6h",     t = c(0, 1, 5, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1.5-3-6h",   t = c(0, 1.5, 3, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1.5-4-6h",   t = c(0, 1.5, 4, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1.5-5-6h",   t = c(0, 1.5, 5, 6)),
  list(fam = "A_0-6h_T0", nom = "0-2-3-6h",     t = c(0, 2, 3, 6)),
  list(fam = "A_0-6h_T0", nom = "0-2-4-6h",     t = c(0, 2, 4, 6)),
  list(fam = "A_0-6h_T0", nom = "0-2-5-6h",     t = c(0, 2, 5, 6)),
  list(fam = "A_0-6h_T0", nom = "0-3-4-6h",     t = c(0, 3, 4, 6)),
  list(fam = "A_0-6h_T0", nom = "0-3-5-6h",     t = c(0, 3, 5, 6)),
  list(fam = "A_0-6h_T0", nom = "0-1-2-4h",     t = c(0, 1, 2, 4)),
  list(fam = "A_0-6h_T0", nom = "0-1-3-5h",     t = c(0, 1, 3, 5)),
  list(fam = "A_0-6h_T0", nom = "0-1.5-3-5h",   t = c(0, 1.5, 3, 5)),
  list(fam = "A_0-6h_T0", nom = "0-2-4-5h",     t = c(0, 2, 4, 5)),
  list(fam = "A_0-6h_T0", nom = "0-1-2-5h",     t = c(0, 1, 2, 5)),
  # Famille B : 0-6h sans T0 (8 schemas)
  list(fam = "B_0-6h_noT0", nom = "0.5-1.5-3-6h", t = c(0.5, 1.5, 3, 6)),
  list(fam = "B_0-6h_noT0", nom = "0.5-1.5-4-6h", t = c(0.5, 1.5, 4, 6)),
  list(fam = "B_0-6h_noT0", nom = "0.5-2-4-6h",   t = c(0.5, 2, 4, 6)),
  list(fam = "B_0-6h_noT0", nom = "1-2-3-6h",     t = c(1, 2, 3, 6)),
  list(fam = "B_0-6h_noT0", nom = "1-2-4-6h",     t = c(1, 2, 4, 6)),
  list(fam = "B_0-6h_noT0", nom = "1-2-5-6h",     t = c(1, 2, 5, 6)),
  list(fam = "B_0-6h_noT0", nom = "1-3-4-6h",     t = c(1, 3, 4, 6)),
  list(fam = "B_0-6h_noT0", nom = "1-3-5-6h",     t = c(1, 3, 5, 6)),
  # Famille C : avec 8h en comparateur (8 schemas)
  list(fam = "C_avec_8h", nom = "0-1-3-8h",     t = c(0, 1, 3, 8)),
  list(fam = "C_avec_8h", nom = "0-1-4-8h",     t = c(0, 1, 4, 8)),
  list(fam = "C_avec_8h", nom = "0-1.5-4-8h",   t = c(0, 1.5, 4, 8)),
  list(fam = "C_avec_8h", nom = "0-2-4-8h",     t = c(0, 2, 4, 8)),
  list(fam = "C_avec_8h", nom = "0-2-5-8h",     t = c(0, 2, 5, 8)),
  list(fam = "C_avec_8h", nom = "0-2-6-8h",     t = c(0, 2, 6, 8)),
  list(fam = "C_avec_8h", nom = "1-2-4-8h",     t = c(1, 2, 4, 8)),
  list(fam = "C_avec_8h", nom = "1-3-6-8h",     t = c(1, 3, 6, 8))
)

# ============================================================
# 4. PHASE 1 : CRIBLAGE RAPIDE DES 36 SCHEMAS SUR IPRED + 10% (n = 806)
# ============================================================
message(sprintf("\n================ PHASE 1 : CRIBLAGE DE %d SCHEMAS (IPRED+10%%, n=%d) [%s] ================",
                length(candidats), nrow(df_m), format(Sys.time(), "%H:%M:%S")))

df_t <- 5; set.seed(2026)
T1_f <- matrix(rnorm(600  * n_r), 600,  n_r) / sqrt(rchisq(600,  df_t) / df_t)
T2_f <- matrix(rnorm(600  * n_r), 600,  n_r) / sqrt(rchisq(600,  df_t) / df_t)
T1_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)
T2_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)

cl <- makeCluster(n_cores)
clusterExport(cl, varlist = c("df_m", "lm_all", "sp", "IPRED_n10_mat", "CENS_n10_mat",
                              "IPRED_pur_mat", "CENS_pur_mat", "T1_f", "T2_f", "T1_h", "T2_h"),
              envir = environment())
clusterExport(cl, varlist = c("cc_sup_mono_t", "integrale_conv_gamma_vec",
                              "integrale_superpos_T", "fit_fb_unimodal"), envir = environment())   # [ported: was .GlobalEnv]

n_occ_tot <- nrow(df_m)
irn_all   <- which(df_m$IND_clean == "0_Rein")
icp_all   <- which(df_m$profil_complet)
i08_all   <- which(is.finite(df_m$AUC_08_obs))

res_p1 <- list()
for (i in seq_along(candidats)) {
  cd   <- candidats[[i]]
  cols <- match(cd$t, t_grid)
  ts   <- cd$t
  clusterExport(cl, varlist = c("cols", "ts"), envir = environment())
  mb <- do.call(rbind, parLapply(cl, seq_len(n_occ_tot), function(k) {
    fit_fb_unimodal(ts, IPRED_n10_mat[k, cols], CENS_n10_mat[k, cols],
                    lm_all[[k]], df_m$AMT_dose[k], sp, T1_f, T2_f, calc_auc8 = FALSE, fast_map = TRUE)
  }))
  pred12 <- mb[, "auc12_med"]
  m_tot <- calc_met(pred12, df_m$AUC_logdown, tibble(Famille = cd$fam, Schema = cd$nom))
  m_rn  <- calc_met(pred12[irn_all], df_m$AUC_logdown[irn_all], tibble(Famille = cd$fam, Schema = cd$nom))
  res_p1[[i]] <- m_tot %>%
    mutate(rRMSE_Rein = m_rn$rRMSE_pct, out20_Rein = m_rn$out20_pct,
           rRMSE_Comp = round(100 * sqrt(mean(((pred12[icp_all] - df_m$AUC_logdown[icp_all]) / df_m$AUC_logdown[icp_all])^2)), 2))
  if (i %% 6 == 0 || i == length(candidats)) {
    message(sprintf("  Progression Phase 1 : %02d/%02d [%s]", i, length(candidats), format(Sys.time(), "%H:%M:%S")))
  }
}

tab_p1 <- bind_rows(res_p1) %>% arrange(rRMSE_pct)
write_csv(tab_p1, file.path(dossier_etape5b, "01_criblage_36_schemas_IPRED10.csv"))
afficher_bloc(tab_p1, "1. CRIBLAGE PHASE 1 (36 SCHEMAS SUR IPRED+10%, n=806, S12 UNIMODAL)")

# ============================================================
# 5. PHASE 2 : RAFFINAGE HAUTE PRECISION (3000 TIRAGES) + DV REELLES + BOOTSTRAP
# ============================================================
top_A <- tab_p1 %>% filter(Famille == "A_0-6h_T0")   %>% slice_head(n = 6) %>% pull(Schema)
top_B <- tab_p1 %>% filter(Famille == "B_0-6h_noT0") %>% slice_head(n = 3) %>% pull(Schema)
top_C <- tab_p1 %>% filter(Famille == "C_avec_8h")   %>% slice_head(n = 3) %>% pull(Schema)
sel_noms <- unique(c(top_A, top_B, top_C, "0-2-4-6h", "1-2-4-6h", "0-2-4-8h", "1-2-4-8h"))
sel_cand <- keep(candidats, ~ .x$nom %in% sel_noms)

message(sprintf("\n================ PHASE 2 : RAFFINAGE DE %d SCHEMAS (3000 TIRAGES + DV REELLES) [%s] ================",
                length(sel_cand), format(Sys.time(), "%H:%M:%S")))

res_p2 <- list()
pred_ipred10_store <- list()
pred_dv_store      <- list()

for (i in seq_along(sel_cand)) {
  cd   <- sel_cand[[i]]
  cols <- match(cd$t, t_grid)
  ts   <- cd$t
  clusterExport(cl, varlist = c("cols", "ts"), envir = environment())

  # 2A. IPRED + 10% bruit analytique (n = 806)
  mb10 <- do.call(rbind, parLapply(cl, seq_len(n_occ_tot), function(k) {
    fit_fb_unimodal(ts, IPRED_n10_mat[k, cols], CENS_n10_mat[k, cols],
                    lm_all[[k]], df_m$AMT_dose[k], sp, T1_h, T2_h, calc_auc8 = TRUE, fast_map = FALSE)
  }))
  pred_ipred10_store[[cd$nom]] <- mb10[, "auc12_med"]

  # 2B. IPRED pur (0% bruit, n = 806) pour documenter l'ecart d'optimisme
  mb0 <- do.call(rbind, parLapply(cl, seq_len(n_occ_tot), function(k) {
    fit_fb_unimodal(ts, IPRED_pur_mat[k, cols], CENS_pur_mat[k, cols],
                    lm_all[[k]], df_m$AMT_dose[k], sp, T1_h, T2_h, calc_auc8 = FALSE, fast_map = FALSE)
  }))

  meta_s <- tibble(Famille = cd$fam, Schema = cd$nom)
  res_p2[[length(res_p2) + 1]] <- calc_met(mb10[, "auc12_med"],        df_m$AUC_logdown,        bind_cols(meta_s, tibble(Source = "1_IPRED_bruit10", Ref = "1_AUC_0-12h_logdown")))
  res_p2[[length(res_p2) + 1]] <- calc_met(mb10[irn_all, "auc12_med"], df_m$AUC_logdown[irn_all], bind_cols(meta_s, tibble(Source = "1_IPRED_bruit10", Ref = "2_Greffe_Renale_0-12h")))
  res_p2[[length(res_p2) + 1]] <- calc_met(mb10[i08_all, "auc8_med"],  df_m$AUC_08_obs[i08_all], bind_cols(meta_s, tibble(Source = "1_IPRED_bruit10", Ref = "3_AUC_0-8h_SANS_extrap")))
  res_p2[[length(res_p2) + 1]] <- calc_met(mb10[icp_all, "auc12_med"], df_m$AUC_logdown[icp_all], bind_cols(meta_s, tibble(Source = "1_IPRED_bruit10", Ref = "4_Complets_gt9h")))
  res_p2[[length(res_p2) + 1]] <- calc_met(mb0[, "auc12_med"],         df_m$AUC_logdown,        bind_cols(meta_s, tibble(Source = "2_IPRED_pur_0pct", Ref = "1_AUC_0-12h_logdown")))

  # 2C. Co-validation sur vraies DV lorsque disponibles (+/- 15 min)
  mlist <- vector("list", n_occ_tot); ok_k <- integer(0)
  for (k in seq_len(n_occ_tot)) {
    sub <- obs_by_occ[[paste(df_m$ID[k], df_m$OCC[k], sep = "_")]]
    if (is.null(sub)) next
    pk <- integer(length(ts)); ok_v <- TRUE
    for (j in seq_along(ts)) {
      dt <- abs(sub$TIME - ts[j]); im <- which.min(dt)
      if (length(im) == 0 || dt[im] > 0.25 || im %in% pk[seq_len(j - 1)]) { ok_v <- FALSE; break }
      pk[j] <- im
    }
    if (ok_v) {
      ok_k <- c(ok_k, k)
      mlist[[k]] <- list(t = sub$TIME[pk], y = sub$DV[pk], c = sub$CENS[pk],
                         lm = lm_all[[k]], amt = df_m$AMT_dose[k])
    }
  }
  if (length(ok_k) >= 100) {
    clusterExport(cl, varlist = c("mlist", "ok_k"), envir = environment())
    mb_dv <- do.call(rbind, parLapply(cl, ok_k, function(k) {
      mk <- mlist[[k]]
      fit_fb_unimodal(mk$t, mk$y, mk$c, mk$lm, mk$amt, sp, T1_h, T2_h, calc_auc8 = TRUE, fast_map = FALSE)
    }))
    sub_df <- df_m[ok_k, ]
    i08_d  <- which(is.finite(sub_df$AUC_08_obs))
    irn_d  <- which(sub_df$IND_clean == "0_Rein")
    icp_d  <- which(sub_df$profil_complet)
    res_p2[[length(res_p2) + 1]] <- calc_met(mb_dv[, "auc12_med"],      sub_df$AUC_logdown,        bind_cols(meta_s, tibble(Source = "3_Vraies_DV", Ref = "1_AUC_0-12h_logdown")))
    res_p2[[length(res_p2) + 1]] <- calc_met(mb_dv[irn_d, "auc12_med"], sub_df$AUC_logdown[irn_d], bind_cols(meta_s, tibble(Source = "3_Vraies_DV", Ref = "2_Greffe_Renale_0-12h")))
    res_p2[[length(res_p2) + 1]] <- calc_met(mb_dv[i08_d, "auc8_med"],  sub_df$AUC_08_obs[i08_d],  bind_cols(meta_s, tibble(Source = "3_Vraies_DV", Ref = "3_AUC_0-8h_SANS_extrap")))
    if (length(icp_d) >= 15) {
      res_p2[[length(res_p2) + 1]] <- calc_met(mb_dv[icp_d, "auc12_med"], sub_df$AUC_logdown[icp_d], bind_cols(meta_s, tibble(Source = "3_Vraies_DV", Ref = "4_Complets_gt9h")))
    }
    pred_dv_store[[cd$nom]] <- tibble(ID = sub_df$ID, OCC = sub_df$OCC, AUC_logdown = sub_df$AUC_logdown, pred = mb_dv[, "auc12_med"])
  }
}
stopCluster(cl)

tab_p2 <- bind_rows(res_p2)
write_csv(tab_p2, file.path(dossier_etape5b, "02_raffinage_top_schemas_S12.csv"))

afficher_bloc(tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "1_AUC_0-12h_logdown") %>% arrange(rRMSE_pct),
              "2A. PHASE 2 (3000 TIRAGES) : IPRED+10% SUR AUC 0-12H LOG-DOWN (n=806)")
afficher_bloc(tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "2_Greffe_Renale_0-12h") %>% arrange(rRMSE_pct),
              "2B. PHASE 2 (3000 TIRAGES) : IPRED+10% GREFFE RENALE SEULE (n=695)")
afficher_bloc(tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "3_AUC_0-8h_SANS_extrap") %>% arrange(rRMSE_pct),
              "2C. PHASE 2 (3000 TIRAGES) : IPRED+10% SUR AUC 0-8H SANS EXTRAPOLATION (n=708)")
afficher_bloc(tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "4_Complets_gt9h") %>% arrange(rRMSE_pct),
              "2D. PHASE 2 (3000 TIRAGES) : IPRED+10% SUR PROFILS COMPLETS > 9H (n=36)")
afficher_bloc(tab_p2 %>% filter(Source == "3_Vraies_DV", Ref == "1_AUC_0-12h_logdown") %>% arrange(rRMSE_pct),
              "2E. CO-VALIDATION DIRECTE SUR VRAIES DV (AUC 0-12H LOG-DOWN)")
afficher_bloc(tab_p2 %>% filter(Source %in% c("1_IPRED_bruit10", "2_IPRED_pur_0pct", "3_Vraies_DV"),
                                Ref == "1_AUC_0-12h_logdown",
                                Schema %in% c("0-2-4-6h", "1-2-4-6h", "0-2-4-8h", "1-2-4-8h")) %>%
                arrange(Schema, Source),
              "2F. CONTROLE D'OPTIMISME : IPRED PUR VS IPRED+10% VS VRAIES DV")

# ============================================================
# 6. TESTS APPARIES PAR BOOTSTRAP GRAPPES PATIENT (2000 REP., IC 95%)
# ============================================================
boot_pair_vec <- function(pA, pB, ref_v, id_v, label_cmp, B = 2000) {
  peA <- (pA - ref_v) / ref_v
  peB <- (pB - ref_v) / ref_v
  by_id <- split(seq_along(ref_v), id_v)
  np <- length(by_id); set.seed(2026)
  dr <- numeric(B); do20 <- numeric(B)
  for (b in seq_len(B)) {
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    dr[b]   <- 100 * (sqrt(mean(peA[ix]^2)) - sqrt(mean(peB[ix]^2)))
    do20[b] <- 100 * (mean(abs(peA[ix]) > 0.20) - mean(abs(peB[ix]) > 0.20))
  }
  tibble(
    Comparaison = label_cmp, n_occ = length(ref_v), n_pat = np,
    Diff_rRMSE_pts = sprintf("%.2f [%.2f ; %.2f]", 100 * (sqrt(mean(peA^2)) - sqrt(mean(peB^2))), quantile(dr, 0.025), quantile(dr, 0.975)),
    Diff_out20_pts = sprintf("%.1f [%.1f ; %.1f]", 100 * (mean(abs(peA) > 0.20) - mean(abs(peB) > 0.20)), quantile(do20, 0.025), quantile(do20, 0.975))
  )
}

best_A <- tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "1_AUC_0-12h_logdown", Famille == "A_0-6h_T0") %>% arrange(rRMSE_pct) %>% slice(1) %>% pull(Schema)
best_B <- tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "1_AUC_0-12h_logdown", Famille == "B_0-6h_noT0") %>% arrange(rRMSE_pct) %>% slice(1) %>% pull(Schema)
best_C <- tab_p2 %>% filter(Source == "1_IPRED_bruit10", Ref == "1_AUC_0-12h_logdown", Famille == "C_avec_8h") %>% arrange(rRMSE_pct) %>% slice(1) %>% pull(Schema)

cmp_list <- list()
for (sc_cmp in setdiff(c(top_A[1:4], best_B, best_C, "0-2-4-6h", "1-2-4-6h"), best_A)) {
  if (sc_cmp %in% names(pred_ipred10_store)) {
    cmp_list[[length(cmp_list) + 1]] <- boot_pair_vec(
      pred_ipred10_store[[sc_cmp]], pred_ipred10_store[[best_A]],
      df_m$AUC_logdown, df_m$ID, sprintf("IPRED+10%% : %s minus %s (meilleur A)", sc_cmp, best_A)
    )
  }
}
if (all(c("0-2-4-6h", "1-2-4-6h") %in% names(pred_dv_store))) {
  dp_dv <- pred_dv_store[["0-2-4-6h"]] %>% rename(p0 = pred) %>%
    inner_join(pred_dv_store[["1-2-4-6h"]] %>% select(ID, OCC, p1 = pred), by = c("ID", "OCC"))
  cmp_list[[length(cmp_list) + 1]] <- boot_pair_vec(dp_dv$p0, dp_dv$p1, dp_dv$AUC_logdown, dp_dv$ID,
                                                    "Vraies DV : 0-2-4-6h minus 1-2-4-6h")
}
if (all(c("0-2-4-8h", "0-2-4-6h") %in% names(pred_dv_store))) {
  dp_dv2 <- pred_dv_store[["0-2-4-8h"]] %>% rename(p8 = pred) %>%
    inner_join(pred_dv_store[["0-2-4-6h"]] %>% select(ID, OCC, p6 = pred), by = c("ID", "OCC"))
  cmp_list[[length(cmp_list) + 1]] <- boot_pair_vec(dp_dv2$p8, dp_dv2$p6, dp_dv2$AUC_logdown, dp_dv2$ID,
                                                    "Vraies DV : 0-2-4-8h minus 0-2-4-6h")
}

tab_boot <- bind_rows(cmp_list)
write_csv(tab_boot, file.path(dossier_etape5b, "03_bootstrap_apparie_patients.csv"))
afficher_bloc(tab_boot, "3. TESTS APPARIES PAR BOOTSTRAP GRAPPES PATIENT (2000 REP., IC 95%)")
  }), finally = stop_log(log_con))
}
