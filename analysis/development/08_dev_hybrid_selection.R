# =============================================================================
# 08_dev_hybrid_selection - Hybrid development: pre-specified GO/NO-GO rule and alpha selection
# -----------------------------------------------------------------------------
# 10-fold patient-grouped cross-validation on the development set only: LOESS
# de-shrinking, glmnet and XGBoost residual corrections on 7 schedules, paired
# bootstrap against full Bayesian estimation and pre-specified GO/NO-GO decision;
# then selection of the elastic-net alpha for the GO schedules (training only).
# Source: myfo_nov_26_nouveau_modele.Rmd, chunk "BENCHMARK 10-FOLD CV GROUPEE PAR PATIENT SUR LES 7 SCHEMAS" + alpha selection
# This is a verbatim port of the original notebook chunk. Only input/output
# paths were adapted (lines marked "[ported: ...]"); outputs are written to the
# run folder. The code runs inside local() so that its helper functions cannot
# mask the shared library used by the main evaluation scripts.
# =============================================================================
source("analysis/00_setup.R")
if (!isTRUE(RUN_DEV_HYBRID)) {
  message("RUN_DEV_HYBRID = FALSE in config/config.R: 08_dev_hybrid_selection skipped.")
} else {
  log_con <- start_log("08_dev_hybrid_selection")
  tryCatch(local({
library(tidyverse)
library(parallel)

# ============================================================
# 0. CONFIGURATION, VERROUS METHODOLOGIQUES ET PACKAGES
# ============================================================
set.seed(2026)

dossier_etape4 <- DIR_WORK   # [ported: path adapted]
dossier_dest   <- file.path(DIR_DEV, "hybrid_selection")   # [ported: path adapted]
if (!dir.exists(dossier_dest)) dir.create(dossier_dest, recursive = TRUE)

f_train_v4 <- F_TRAIN_V4   # [ported: path adapted]
dir_m      <- dirname(F_S12_POP)   # [ported: path adapted]

if (!file.exists(f_train_v4)) stop("Base d'entrainement introuvable : ", f_train_v4)
if (!file.exists(file.path(dir_m, "populationParameters.txt"))) stop("Modele S12 introuvable : ", dir_m)

has_glmnet  <- requireNamespace("glmnet",  quietly = TRUE)
has_xgboost <- requireNamespace("xgboost", quietly = TRUE)
if (!has_glmnet)  warning("Package glmnet non installe : le modele Hybride_Destere_glmnet sera ignore.")
if (!has_xgboost) warning("Package xgboost non installe : le modele Hybride_Destere_XGB sera ignore.")

n_cores <- max(1L, min(detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
if (!is.finite(n_cores) || n_cores < 1L) n_cores <- 2L

cat("============================================================\n")
cat("GARDE-FOU ACTIF : BASE TEST EXTERNE STRICTEMENT NON CHARGEE\n")
cat(sprintf("Packages : glmnet = %s | xgboost = %s | coeurs = %d\n", has_glmnet, has_xgboost, n_cores))
cat("============================================================\n")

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

afficher_bloc <- function(df, titre) {
  options(width = 250)
  cat("\n============================================================\n")
  cat(titre, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}

# ============================================================
# 1. CHARGEMENT DE LA COHORTE D'ENTRAINEMENT (n = 806 RICHES) ET S12
# ============================================================
tr_v4 <- lire_mlx(f_train_v4)

obs_tr <- tr_v4 %>%
  mutate(
    ID = num_safe(ID), OCC = num_safe(OCC), TIME = num_safe(TIME),
    DV = num_safe(DV), MDV = num_safe(MDV),
    CENS = as.integer(trimws(as.character(CENS)) == "1")
  ) %>%
  filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0, TIME <= 12.25) %>%
  mutate(DV_eff = ifelse(CENS == 1L, DV / 2, DV))

occ_riches <- obs_tr %>%
  group_by(ID, OCC) %>%
  summarise(n_pts = n(), t_last = max(TIME), .groups = "drop") %>%
  filter(n_pts >= 6, t_last >= 6)

calc_nca_ld <- function(t_v, c_v, ii = 12) {
  o <- order(t_v); t_v <- t_v[o]; c_v <- c_v[o]
  has_c0 <- any(abs(t_v) <= 1e-4); t_last <- max(t_v)
  c0_v   <- if (has_c0) c_v[1] else c_v[length(c_v)]
  tc <- t_v; cc <- c_v
  if (!has_c0) { tc <- c(0, tc); cc <- c(c0_v, cc) }
  if (t_last < ii - 1e-4) { tc <- c(tc, ii); cc <- c(cc, c0_v) }
  dt <- diff(tc); c1 <- cc[-length(cc)]; c2 <- cc[-1]
  slin <- 0.5 * dt * (c1 + c2)
  sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
  tibble(AUC_logdown = sum(sld), t_last = t_last, has_c0 = has_c0)
}

meta_tr <- tr_v4 %>%
  mutate(ID = num_safe(ID), OCC = num_safe(OCC), AMT = num_safe(AMT)) %>%
  group_by(ID, OCC) %>%
  summarise(
    AMT_dose       = first(AMT[!is.na(AMT) & AMT > 0]),
    PG_early_clean = first(num_safe(PG_early_clean)),
    IND_clean      = first(trimws(as.character(IND_clean))),
    SEX_0          = first(trimws(as.character(SEX_0))),
    COT_ciclo      = first(trimws(as.character(COT_ciclo))),
    .groups        = "drop"
  )

res_tr <- obs_tr %>%
  semi_join(occ_riches, by = c("ID", "OCC")) %>%
  group_by(ID, OCC) %>% reframe(calc_nca_ld(TIME, DV_eff, ii = 12)) %>%
  left_join(meta_tr, by = c("ID", "OCC")) %>%
  filter(!is.na(AMT_dose), AUC_logdown > 0)

obs_tr_by <- obs_tr %>%
  semi_join(res_tr, by = c("ID", "OCC")) %>%
  mutate(key = paste(ID, OCC, sep = "_")) %>%
  group_split(key) %>% setNames(map_chr(., ~ .x$key[1]))

cat(sprintf("Cohorte d'entrainement prete : n_occ = %d | n_pat = %d\n",
            nrow(res_tr), n_distinct(res_tr$ID)))

# Parametres figes de S12_omB060_monoErr
chol_safe <- function(M) {
  ev <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
  ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8)), nrow = nrow(M)) %*% t(ev$vectors)
}

dp <- lire_mlx(file.path(dir_m, "populationParameters.txt"))
pv <- setNames(num_safe(dp[[2]]), dp[[1]])
p8 <- c("CL_F", "beta", "d_alpha", "u_fa", "u_f1", "u_t1", "sh2", "db2")
pop8 <- setNames(vapply(paste0(p8, "_pop"), function(nm) pv[[nm]], numeric(1)), p8)
om8  <- setNames(vapply(paste0("omega_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
ga8  <- setNames(vapply(paste0("gamma_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
idx_R <- which((om8 > 0) | (ga8 > 0)); n_r <- length(idx_R)
Sig   <- diag(om8[idx_R]^2 + ga8[idx_R]^2, nrow = n_r, ncol = n_r)

var_prior_CL <- om8["CL_F"]^2 + ga8["CL_F"]^2

sp <- list(
  db1_fix = 20, log_pop = log(pop8), betas_cl = pv[grep("^beta_CL_F_", names(pv))],
  a_err = pv[["a"]], idx_R = unname(idx_R), idx_ut1_in_R = which(names(idx_R) == "u_t1"),
  Sig_inv = solve(Sig), L_sig = chol_safe(Sig)
)

get_lm <- function(rw, sp) {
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
# 2. MOTEUR S12 FULL BAYESIAN + EXTRACTION EC, PARAMETRES POST-HOC ET INCERTITUDE
# ============================================================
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

w_quantile <- function(v, w, probs) {
  ok <- is.finite(v) & is.finite(w) & w >= 0
  if (!any(ok)) return(rep(NA_real_, length(probs)))
  vo <- v[ok]; wo <- w[ok]; wo <- wo / sum(wo)
  o  <- order(vo); vo <- vo[o]; cw <- cumsum(wo[o])
  vapply(probs, function(pr) vo[which(cw >= pr)[1]], numeric(1))
}

# Retourne MAP, FB (med, mean, cv, iqr, ess), parametres post-hoc (CL, beta, u_f1, u_t1, db2),
# et concentrations predites EC_j aux temps exacts de prelevement (pour residus OC/EC de Destere et al.)
fit_fb_destere <- function(t_obs, y_obs, cens_obs, log_mu, amt, sp, T1, T2, df_t = 5) {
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
  grid_u <- seq(-2.8, 2.8, length.out = 9)
  gv     <- vapply(grid_u, function(u0) { e0 <- numeric(n_r); e0[idx_ut1] <- u0; obj_fn(e0) }, numeric(1))
  starts <- unique(c(0.0, grid_u[order(gv)[1:2]]))
  eta_map <- numeric(n_r); best_val <- Inf
  for (u0 in starts) {
    e0 <- numeric(n_r); e0[idx_ut1] <- u0
    opt <- tryCatch({
      f1 <- nlminb(e0, obj_fn, lower = lb, upper = ub, control = list(eval.max = 180, iter.max = 100, rel.tol = 1e-6))
      list(par = f1$par, value = f1$objective)
    }, error = function(e) {
      f2 <- optim(e0, obj_fn, method = "L-BFGS-B", lower = lb, upper = ub, control = list(maxit = 180))
      list(par = f2$par, value = f2$value)
    })
    if (is.finite(opt$value) && opt$value < best_val) { best_val <- opt$value; eta_map <- opt$par }
  }

  lp_m <- log_mu; lp_m[idx_R] <- lp_m[idx_R] + eta_map; p_map <- exp(lp_m)
  auc_map <- amt / p_map[1]

  s1 <- 1.25; s2 <- 0.70
  eta_mat <- rbind((T1 %*% L_sig) * s1, sweep((T2 %*% L_sig) * s2, 2, eta_map, "+"))
  M_tot <- nrow(eta_mat)
  Q0 <- rowSums((eta_mat %*% Sig_inv) * eta_mat)
  dm <- sweep(eta_mat, 2, eta_map, "-"); Qm <- rowSums((dm %*% Sig_inv) * dm)
  logp <- -0.5 * Q0
  l1 <- -n_r * log(s1) - 0.5 * (df_t + n_r) * log1p(Q0 / (df_t * s1^2))
  l2 <- -n_r * log(s2) - 0.5 * (df_t + n_r) * log1p(Qm / (df_t * s2^2))
  lmx <- pmax(l1, l2); logq <- lmx + log(0.5 * exp(l1 - lmx) + 0.5 * exp(l2 - lmx))

  lp_mat <- matrix(rep(log_mu, each = M_tot), nrow = M_tot)
  lp_mat[, idx_R] <- lp_mat[, idx_R] + eta_mat
  pm <- exp(lp_mat)

  CC_mat <- matrix(NA_real_, nrow = M_tot, ncol = n_t)
  loglik <- numeric(M_tot)
  for (j in seq_len(n_t)) {
    ccj <- cc_sup_mono_t(t_obs[j], pm, amt, db1_fix, tau = tau)
    CC_mat[, j] <- ccj
    z_j <- (log_y[j] - log(pmax(ccj, 1e-12))) / a_use
    loglik <- if (cens_obs[j] == 1L) loglik + pnorm(z_j, log.p = TRUE) else loglik - 0.5 * (z_j^2)
  }
  logw <- loglik + logp - logq
  logw[!is.finite(logw) | (apply(abs(eta_mat), 1, max) > 6.5)] <- -Inf

  if (all(!is.finite(logw))) {
    ec_map <- vapply(seq_len(n_t), function(j) cc_sup_mono_t(t_obs[j], matrix(p_map, 1), amt, db1_fix, tau = tau), numeric(1))
    out <- c(auc_map = auc_map, auc_fb_med = auc_map, auc_fb_mean = auc_map,
             cv_post = 0.25, iqr_rel_post = 0.30, skew_post = 0, ess = 1,
             cl_fb = p_map[1], beta_fb = p_map[2], uf1_fb = p_map[5], ut1_fb = p_map[6], db2_fb = p_map[8],
             eta_cl_fb = eta_map[1], ec_map)
    names(out)[14:(13 + n_t)] <- paste0("EC", seq_len(n_t))
    return(out)
  }

  w <- exp(logw - max(logw)); w <- w / sum(w); ess <- 1 / sum(w^2)
  auc_v <- amt / pm[, 1]
  ok <- is.finite(auc_v) & auc_v > 0
  w <- w[ok] / sum(w[ok]); auc_v <- auc_v[ok]; pm_ok <- pm[ok, , drop = FALSE]; CC_ok <- CC_mat[ok, , drop = FALSE]

  q_auc <- w_quantile(auc_v, w, c(0.25, 0.50, 0.75))
  auc_med  <- q_auc[2]
  auc_mean <- sum(w * auc_v)
  auc_sd   <- sqrt(max(sum(w * (auc_v - auc_mean)^2), 0))
  cv_post  <- auc_sd / max(auc_mean, 1e-6)
  iqr_rel  <- (q_auc[3] - q_auc[1]) / max(auc_med, 1e-6)
  skew_p   <- log(max(auc_mean, 1e-6) / max(auc_med, 1e-6))

  # Parametres post-hoc (medianes a posteriori) et EC (moyenne geometrique a posteriori)
  cl_fb   <- amt / auc_med
  beta_fb <- w_quantile(pm_ok[, 2], w, 0.50)
  uf1_fb  <- w_quantile(pm_ok[, 5], w, 0.50)
  ut1_fb  <- w_quantile(pm_ok[, 6], w, 0.50)
  db2_fb  <- w_quantile(pm_ok[, 8], w, 0.50)
  eta_cl  <- log(cl_fb) - log_mu[1]
  ec_vec  <- vapply(seq_len(n_t), function(j) exp(sum(w * log(pmax(CC_ok[, j], 1e-6)))), numeric(1))

  out <- c(auc_map = auc_map, auc_fb_med = auc_med, auc_fb_mean = auc_mean,
           cv_post = cv_post, iqr_rel_post = iqr_rel, skew_post = skew_p, ess = ess,
           cl_fb = cl_fb, beta_fb = beta_fb, uf1_fb = uf1_fb, ut1_fb = ut1_fb, db2_fb = db2_fb,
           eta_cl_fb = eta_cl, ec_vec)
  names(out)[14:(13 + n_t)] <- paste0("EC", seq_len(n_t))
  out
}

# ============================================================
# 3. INGENIERIE DE VARIABLES DESTERE ET AL. (2022) + FULL BAYESIAN
# ============================================================
build_destere_features <- function(OC_mat, EC_mat, bay_mat, df_sub, ts) {
  n <- nrow(OC_mat); K <- ncol(OC_mat)
  OC_s <- pmax(OC_mat, 0.05)
  EC_s <- pmax(EC_mat, 0.05)

  feat <- list()
  # (1) OC, log(OC), EC, log(EC) et residus OC-EC, OC/EC, log(OC/EC) [coeur Destere et al. 2022]
  for (j in seq_len(K)) {
    feat[[paste0("OC", j)]]        <- OC_mat[, j]
    feat[[paste0("logOC", j)]]     <- log(OC_s[, j])
    feat[[paste0("EC", j)]]        <- EC_mat[, j]
    feat[[paste0("diff_OC_EC", j)]] <- OC_mat[, j] - EC_mat[, j]
    feat[[paste0("ratio_OC_EC", j)]] <- pmin(OC_s[, j] / EC_s[, j], 10)
    feat[[paste0("logR_OC_EC", j)]]  <- log(OC_s[, j] / EC_s[, j])
  }
  # Residus agreges (biais moyen et dispersion des residus sur le profil LSS)
  logR_mat <- log(OC_s / EC_s)
  feat[["mean_logR_OC_EC"]] <- rowMeans(logR_mat)
  feat[["sd_logR_OC_EC"]]   <- apply(logR_mat, 1, sd)
  feat[["last_logR_OC_EC"]] <- logR_mat[, K]

  # (2) Differences, ratios et ratios relatifs entre OC (Destere et al. 2022)
  for (a in seq_len(K - 1)) {
    for (b in (a + 1):K) {
      feat[[paste0("dOC_", a, "_", b)]]  <- OC_mat[, a] - OC_mat[, b]
      feat[[paste0("rOC_", b, "_", a)]]  <- pmin(OC_s[, b] / OC_s[, a], 20)
      feat[[paste0("lrOC_", b, "_", a)]] <- log(OC_s[, b] / OC_s[, a])
    }
  }

  # (3) AUC partielle trapezoidale sur les temps LSS
  dt_s <- diff(ts)
  auc_p <- rowSums(sweep(0.5 * (OC_mat[, -K, drop = FALSE] + OC_mat[, -1, drop = FALSE]), 2, dt_s, "*"))
  feat[["log_auc_part"]] <- log(pmax(auc_p, 0.1))

  # (4) Parametres post-hoc S12 et incertitude a posteriori Full Bayesian
  feat[["log_auc_fb"]]   <- log(pmax(bay_mat[, "auc_fb_med"], 0.1))
  feat[["log_auc_map"]]  <- log(pmax(bay_mat[, "auc_map"], 0.1))
  feat[["log_fb_vs_map"]] <- log(pmax(bay_mat[, "auc_fb_med"], 0.1) / pmax(bay_mat[, "auc_map"], 0.1))
  feat[["log_cl_fb"]]    <- log(pmax(bay_mat[, "cl_fb"], 0.05))
  feat[["eta_cl_fb"]]    <- bay_mat[, "eta_cl_fb"]
  feat[["log_beta_fb"]]  <- log(pmax(bay_mat[, "beta_fb"], 1e-4))
  feat[["log_uf1_fb"]]   <- log(pmax(bay_mat[, "uf1_fb"], 1e-4))
  feat[["log_ut1_fb"]]   <- log(pmax(bay_mat[, "ut1_fb"], 1e-4))
  feat[["log_db2_fb"]]   <- log(pmax(bay_mat[, "db2_fb"], 1e-4))
  feat[["cv_post"]]      <- pmin(bay_mat[, "cv_post"], 2)
  feat[["iqr_rel_post"]] <- pmin(bay_mat[, "iqr_rel_post"], 3)
  feat[["skew_post"]]    <- pmax(pmin(bay_mat[, "skew_post"], 1), -1)
  feat[["log_ess"]]      <- log(pmax(bay_mat[, "ess"], 1))

  # (5) Dose et covariables du modele S12
  feat[["log_dose"]]  <- log(df_sub$AMT_dose)
  feat[["PG_early"]]  <- df_sub$PG_early_clean
  feat[["ind_foie"]]  <- as.numeric(df_sub$IND_clean == "1_Foie")
  feat[["ind_cp"]]    <- as.numeric(df_sub$IND_clean == "2_CoeurPoumon")
  feat[["ind_autre"]] <- as.numeric(df_sub$IND_clean == "3_Autre")
  feat[["sex_0"]]     <- as.numeric(df_sub$SEX_0 == "1_Sex0")
  feat[["ciclo"]]     <- as.numeric(df_sub$COT_ciclo == "1_Ciclo")

  M <- do.call(cbind, feat)
  M[!is.finite(M)] <- 0
  M
}

# ============================================================
# 4. METRIQUES, SHRINKAGE (DESTERE 2022) ET BOOTSTRAP APPARIE PATIENT
# ============================================================
eval_fold_metrics <- function(pred, ref, id_v, amt_v, log_mu_cl, eta_cl_fb, var_pr_cl, lbl) {
  pe <- (pred - ref) / ref
  eta_ref <- log(amt_v / ref) - log_mu_cl
  eta_x   <- log(amt_v / pmax(pred, 0.1)) - log_mu_cl
  shrink  <- 100 * (1 - var(eta_x) / var_pr_cl)
  ov_imp  <- 100 * (1 - sum(abs(eta_ref - eta_x)) / sum(abs(eta_ref - eta_cl_fb)))
  bind_cols(lbl, tibble(
    n            = length(pred),
    n_pat        = n_distinct(id_v),
    rho          = round(cor(pred, ref, method = "spearman"), 3),
    rMPE_pct     = round(100 * mean(pe), 2),
    rRMSE_pct    = round(100 * sqrt(mean(pe^2)), 2),
    MdPE_pct     = round(100 * median(pe), 2),
    MdAPE_pct    = round(100 * median(abs(pe)), 2),
    out15_pct    = round(100 * mean(abs(pe) > 0.15), 1),
    out20_pct    = round(100 * mean(abs(pe) > 0.20), 1),
    Shrinkage_pct = round(shrink, 1),
    Eta_Improv_pct = round(ov_imp, 1)
  ))
}

boot_vs_fb <- function(pred_hyb, pred_fb, ref, id_v, lbl, B = 2000) {
  peH <- (pred_hyb - ref) / ref
  peF <- (pred_fb  - ref) / ref
  by_id <- split(seq_along(ref), id_v)
  np <- length(by_id); set.seed(2026)
  dr <- numeric(B); do20 <- numeric(B)
  for (b in seq_len(B)) {
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    dr[b]   <- 100 * (sqrt(mean(peH[ix]^2)) - sqrt(mean(peF[ix]^2)))
    do20[b] <- 100 * (mean(abs(peH[ix]) > 0.20) - mean(abs(peF[ix]) > 0.20))
  }
  d_rms <- 100 * (sqrt(mean(peH^2)) - sqrt(mean(peF^2)))
  d_o20 <- 100 * (mean(abs(peH) > 0.20) - mean(abs(peF) > 0.20))
  r_hyb <- 100 * sqrt(mean(peH^2))
  ci_r  <- quantile(dr, c(0.025, 0.975))
  ci_o  <- quantile(do20, c(0.025, 0.975))
  sig   <- (ci_r[2] < 0) || (ci_o[2] < 0)
  clin  <- (r_hyb < 20.0) || (d_o20 <= -2.0)
  go_flag <- if (sig && clin) "GO_Test_Externe" else "NO_GO"

  bind_cols(lbl, tibble(
    Diff_rRMSE_IC95 = sprintf("%.2f [%.2f ; %.2f]", d_rms, ci_r[1], ci_r[2]),
    Diff_out20_IC95 = sprintf("%.1f [%.1f ; %.1f]", d_o20, ci_o[1], ci_o[2]),
    Decision_PreSpec = go_flag
  ))
}

# ============================================================
# 5. BENCHMARK 10-FOLD CV GROUPEE PAR PATIENT SUR LES 7 SCHEMAS
# ============================================================
schemas_7 <- list(
  "1_3pts : 1-3-6h"      = c(1, 3, 6),
  "2_3pts : 1-4-6h"      = c(1, 4, 6),
  "3_3pts : 0-3-6h"      = c(0, 3, 6),
  "4_3pts : 0-2-6h"      = c(0, 2, 6),
  "5_4pts : 0-2-4-6h"    = c(0, 2, 4, 6),
  "6_4pts : 0-2-4-8h"    = c(0, 2, 4, 8),
  "7_5pts : 0-2-4-6-8h"  = c(0, 2, 4, 6, 8)
)

df_t <- 5; set.seed(2026)
T1_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)
T2_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)

cl <- makeCluster(n_cores)
clusterExport(cl, varlist = c("sp", "T1_h", "T2_h"), envir = environment())
clusterExport(cl, varlist = c("cc_sup_mono_t", "w_quantile", "fit_fb_destere"), envir = environment())   # [ported: was .GlobalEnv]

res_perf <- list()
res_boot <- list()
res_vip  <- list()

for (ns in names(schemas_7)) {
  ts <- schemas_7[[ns]]
  message(sprintf("\n--- Schema %s [%s] ---", ns, format(Sys.time(), "%H:%M:%S")))

  # Extraction des vraies DV disponibles (+/- 15 min) dans la base train
  mlist <- vector("list", nrow(res_tr)); ok_k <- integer(0)
  OC_list <- list()
  for (k in seq_len(nrow(res_tr))) {
    sub <- obs_tr_by[[paste(res_tr$ID[k], res_tr$OCC[k], sep = "_")]]
    if (is.null(sub)) next
    pk <- integer(length(ts)); valid <- TRUE
    for (j in seq_along(ts)) {
      dt <- abs(sub$TIME - ts[j]); im <- which.min(dt)
      if (length(im) == 0 || dt[im] > 0.25 || im %in% pk[seq_len(j - 1)]) { valid <- FALSE; break }
      pk[j] <- im
    }
    if (valid) {
      ok_k <- c(ok_k, k)
      OC_list[[length(OC_list) + 1]] <- sub$DV_eff[pk]
      mlist[[k]] <- list(t = sub$TIME[pk], y = sub$DV[pk], c = sub$CENS[pk],
                         lm = get_lm(res_tr[k, ], sp), amt = res_tr$AMT_dose[k])
    }
  }
  dsub <- res_tr[ok_k, ]
  OC_mat <- do.call(rbind, OC_list)
  log_mu_cl <- vapply(ok_k, function(k) mlist[[k]]$lm[1], numeric(1))

  # Etape A : Estimation Full Bayesian S12 (3000 tirages) + extraction EC et parametres post-hoc
  clusterExport(cl, varlist = c("mlist", "ok_k"), envir = environment())
  bay_mat <- do.call(rbind, parLapply(cl, ok_k, function(k) {
    mk <- mlist[[k]]
    fit_fb_destere(mk$t, mk$y, mk$c, mk$lm, mk$amt, sp, T1_h, T2_h)
  }))
  EC_mat <- bay_mat[, paste0("EC", seq_along(ts)), drop = FALSE]

  # Etape B : Construction des features Destere et al. et cible residuelle log(AUC_ref / AUC_FB)
  X_all   <- build_destere_features(OC_mat, EC_mat, bay_mat, dsub, ts)
  y_err   <- log(dsub$AUC_logdown / pmax(bay_mat[, "auc_fb_med"], 0.1))
  eta_ref <- log(dsub$AMT_dose / dsub$AUC_logdown) - log_mu_cl
  eta_fb  <- bay_mat[, "eta_cl_fb"]

  # Attribution reproductible des 10 plis groupes par ID patient
  set.seed(2026)
  u_pat <- sample(unique(dsub$ID))
  p_fld <- setNames(rep(1:10, length.out = length(u_pat)), as.character(u_pat))
  fold_id <- unname(p_fld[as.character(dsub$ID)])

  pred_loess  <- numeric(nrow(dsub))
  pred_glmnet <- if (has_glmnet)  numeric(nrow(dsub)) else rep(NA_real_, nrow(dsub))
  pred_xgb    <- if (has_xgboost) numeric(nrow(dsub)) else rep(NA_real_, nrow(dsub))

  # Etape C : CV externe 10-fold sans fuite (hyperparametres regles en CV interne 5-fold patient)
  for (f in 1:10) {
    tr <- which(fold_id != f); te <- which(fold_id == f)

    # Plis internes (5-fold groupes par patient)
    set.seed(2026 + f)
    up_in <- sample(unique(dsub$ID[tr]))
    pf_in <- setNames(rep(1:5, length.out = length(up_in)), as.character(up_in))
    fid_in <- unname(pf_in[as.character(dsub$ID[tr])])

    # 1. LOESS de-shrinking (Baklouti et al. 2022)
    fit_lo <- tryCatch(
      loess(e_ref ~ e_fb, data = data.frame(e_ref = eta_ref[tr], e_fb = eta_fb[tr]),
            span = 0.75, control = loess.control(surface = "direct")),
      error = function(e) NULL
    )
    if (!is.null(fit_lo)) {
      eta_hat_te <- as.numeric(predict(fit_lo, newdata = data.frame(e_fb = eta_fb[te])))
      eta_hat_te[!is.finite(eta_hat_te)] <- eta_fb[te][!is.finite(eta_hat_te)]
      pred_loess[te] <- dsub$AMT_dose[te] / exp(log_mu_cl[te] + eta_hat_te)
    } else {
      pred_loess[te] <- bay_mat[te, "auc_fb_med"]
    }

    # Filtrage colonnes a variance non nulle dans le pli d'apprentissage
    sds <- apply(X_all[tr, , drop = FALSE], 2, sd)
    keep_c <- which(is.finite(sds) & sds > 1e-8)
    X_tr <- X_all[tr, keep_c, drop = FALSE]
    X_te <- X_all[te, keep_c, drop = FALSE]

    # 2. Hybride Destere - glmnet (Elastic-Net tune en CV interne 5-fold patient)
    if (has_glmnet) {
      best_cvm <- Inf; best_fit <- NULL
      for (al in c(0, 0.25, 0.5, 0.75, 1)) {
        cv_g <- glmnet::cv.glmnet(X_tr, y_err[tr], alpha = al, foldid = fid_in, standardize = TRUE)
        cm <- min(cv_g$cvm)
        if (is.finite(cm) && cm < best_cvm) { best_cvm <- cm; best_fit <- cv_g }
      }
      err_hat <- as.numeric(predict(best_fit, newx = X_te, s = "lambda.min"))
      err_hat <- pmax(pmin(err_hat, 1.0), -1.0)
      pred_glmnet[te] <- bay_mat[te, "auc_fb_med"] * exp(err_hat)
    }

    # 3. Hybride Destere - XGBoost (nrounds tune en CV interne 5-fold patient)
    if (has_xgboost) {
      in_folds <- lapply(1:5, function(j) which(fid_in == j))
      dtr_x <- xgboost::xgb.DMatrix(data = X_tr, label = y_err[tr])
      dte_x <- xgboost::xgb.DMatrix(data = X_te)
      par_x <- list(objective = "reg:squarederror", eta = 0.03, max_depth = 3,
                    min_child_weight = 10, subsample = 0.8, colsample_bytree = 0.7,
                    lambda = 5, alpha = 0.5)
      cv_x <- xgboost::xgb.cv(params = par_x, data = dtr_x, nrounds = 250,
                              folds = in_folds, early_stopping_rounds = 25, verbose = 0)
      best_nr <- which.min(cv_x$evaluation_log$test_rmse_mean)
      best_nr <- max(15L, min(as.integer(best_nr), 250L))
      mod_x   <- xgboost::xgb.train(params = par_x, data = dtr_x, nrounds = best_nr, verbose = 0)
      err_x   <- as.numeric(predict(mod_x, dte_x))
      err_x   <- pmax(pmin(err_x, 1.0), -1.0)
      pred_xgb[te] <- bay_mat[te, "auc_fb_med"] * exp(err_x)
    }
  }

  # Etape D : Evaluation CV10 + Bootstrap apparie patient + Decision GO/NO-GO
  fb_p <- bay_mat[, "auc_fb_med"]
  mp_p <- bay_mat[, "auc_map"]

  res_perf[[length(res_perf) + 1]] <- eval_fold_metrics(mp_p, dsub$AUC_logdown, dsub$ID, dsub$AMT_dose, log_mu_cl, eta_fb, var_prior_CL, tibble(Schema = ns, Methode = "1_MAP_BE_S12"))
  res_perf[[length(res_perf) + 1]] <- eval_fold_metrics(fb_p, dsub$AUC_logdown, dsub$ID, dsub$AMT_dose, log_mu_cl, eta_fb, var_prior_CL, tibble(Schema = ns, Methode = "2_FullBayes_S12"))
  res_perf[[length(res_perf) + 1]] <- eval_fold_metrics(pred_loess, dsub$AUC_logdown, dsub$ID, dsub$AMT_dose, log_mu_cl, eta_fb, var_prior_CL, tibble(Schema = ns, Methode = "3_FB_LOESS_Baklouti"))
  res_boot[[length(res_boot) + 1]] <- boot_vs_fb(pred_loess, fb_p, dsub$AUC_logdown, dsub$ID, tibble(Schema = ns, Methode = "3_FB_LOESS_Baklouti"))

  if (has_glmnet) {
    res_perf[[length(res_perf) + 1]] <- eval_fold_metrics(pred_glmnet, dsub$AUC_logdown, dsub$ID, dsub$AMT_dose, log_mu_cl, eta_fb, var_prior_CL, tibble(Schema = ns, Methode = "4_Hybride_Destere_glmnet"))
    res_boot[[length(res_boot) + 1]] <- boot_vs_fb(pred_glmnet, fb_p, dsub$AUC_logdown, dsub$ID, tibble(Schema = ns, Methode = "4_Hybride_Destere_glmnet"))
  }
  if (has_xgboost) {
    res_perf[[length(res_perf) + 1]] <- eval_fold_metrics(pred_xgb, dsub$AUC_logdown, dsub$ID, dsub$AMT_dose, log_mu_cl, eta_fb, var_prior_CL, tibble(Schema = ns, Methode = "5_Hybride_Destere_XGB"))
    res_boot[[length(res_boot) + 1]] <- boot_vs_fb(pred_xgb, fb_p, dsub$AUC_logdown, dsub$ID, tibble(Schema = ns, Methode = "5_Hybride_Destere_XGB"))
  }

  # Extraction de l'importance des variables (sur train complet) pour 0-2-4-8h et 0-2-4-6-8h
  if (ns %in% c("6_4pts : 0-2-4-8h", "7_5pts : 0-2-4-6-8h")) {
    sds_all <- apply(X_all, 2, sd); kc <- which(is.finite(sds_all) & sds_all > 1e-8)
    X_sc <- scale(X_all[, kc, drop = FALSE])
    if (has_glmnet) {
      cv_f <- glmnet::cv.glmnet(X_sc, y_err, alpha = 0.5, foldid = fold_id, standardize = FALSE)
      cf   <- as.numeric(coef(cv_f, s = "lambda.min"))[-1]
      ord  <- order(abs(cf), decreasing = TRUE)[seq_len(min(10, length(cf)))]
      res_vip[[length(res_vip) + 1]] <- tibble(Schema = ns, Algo = "glmnet_std_coef",
                                               Feature = colnames(X_sc)[ord], Importance = round(abs(cf[ord]), 4))
    }
    if (has_xgboost) {
      d_all <- xgboost::xgb.DMatrix(data = X_all[, kc, drop = FALSE], label = y_err)
      mx_f  <- xgboost::xgb.train(params = list(objective = "reg:squarederror", eta = 0.03, max_depth = 3,
                                                min_child_weight = 10, subsample = 0.8, colsample_bytree = 0.7,
                                                lambda = 5, alpha = 0.5),
                                  data = d_all, nrounds = 100, verbose = 0)
      imp   <- xgboost::xgb.importance(feature_names = colnames(X_all)[kc], model = mx_f)
      res_vip[[length(res_vip) + 1]] <- tibble(Schema = ns, Algo = "XGBoost_Gain",
                                               Feature = imp$Feature[seq_len(min(10, nrow(imp)))],
                                               Importance = round(imp$Gain[seq_len(min(10, nrow(imp)))], 4))
    }
  }
}
stopCluster(cl)

tab_perf <- bind_rows(res_perf)
tab_boot <- bind_rows(res_boot)
tab_vip  <- bind_rows(res_vip)

write_csv(tab_perf, file.path(dossier_dest, "01_CV10_train_Destere_hybride_performances.csv"))
write_csv(tab_boot, file.path(dossier_dest, "02_CV10_train_bootstrap_GO_NOGO.csv"))
if (nrow(tab_vip) > 0) write_csv(tab_vip, file.path(dossier_dest, "03_top10_variable_importance_Destere.csv"))

afficher_bloc(tab_perf, "1. PERFORMANCES CV 10-FOLD PATIENT (BASE TRAIN SEULE) : FULL BAYES VS HYBRIDES DESTERE & LOESS")
afficher_bloc(tab_boot, "2. TESTS APPARIES PAR BOOTSTRAP PATIENT (HYBRIDE MINUS FULL BAYES) & DECISION GO/NO-GO")
if (nrow(tab_vip) > 0) {
  afficher_bloc(tab_vip, "3. TOP 10 VARIABLES PREDICTIVES DE L'ERREUR RESIDUELLE (0-2-4-8H ET 0-2-4-6-8H)")
}

# ---- Alpha of the elastic net for the GO schedules, selected on the development set only ----
# Source: myfo_nov_26_nouveau_modele.Rmd, chunk "VALIDATION EXTERNE SECONDAIRE DES 2 MODELES GO",
# section 4 (training part only; the held-out evaluation of that chunk is superseded by script 10).
extraire_dv <- function(df_m, obs_list, ts) {
  ml <- vector("list", nrow(df_m)); ok_k <- integer(0); OC_l <- list()
  for (k in seq_len(nrow(df_m))) {
    sub <- obs_list[[paste(df_m$ID[k], df_m$OCC[k], sep = "_")]]
    if (is.null(sub)) next
    pk <- integer(length(ts)); valid <- TRUE
    for (j in seq_along(ts)) {
      dt <- abs(sub$TIME - ts[j]); im <- which.min(dt)
      if (length(im) == 0 || dt[im] > 0.25 || im %in% pk[seq_len(j - 1)]) { valid <- FALSE; break }
      pk[j] <- im
    }
    if (valid) {
      ok_k <- c(ok_k, k); OC_l[[length(OC_l) + 1]] <- sub$DV_eff[pk]
      ml[[k]] <- list(t = sub$TIME[pk], y = sub$DV[pk], c = sub$CENS[pk],
                      lm = get_lm(df_m[k, ], sp), amt = df_m$AMT_dose[k])
    }
  }
  list(ok = ok_k, df = df_m[ok_k, ], OC = do.call(rbind, OC_l), mlist = ml,
       log_mu_cl = vapply(ok_k, function(k) ml[[k]]$lm[1], numeric(1)))
}


schemas_go <- list("4pts : 0-2-4-8h" = c(0, 2, 4, 8), "5pts : 0-2-4-6-8h" = c(0, 2, 4, 6, 8))
df_t <- 5; set.seed(2026)
T1_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)
T2_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)
cl <- makeCluster(n_cores)
clusterExport(cl, varlist = c("sp", "T1_h", "T2_h", "cc_sup_mono_t", "w_quantile", "fit_fb_destere"), envir = environment())
tab_alpha <- list()
for (ns in names(schemas_go)) {
  ts <- schemas_go[[ns]]
  ex_tr <- extraire_dv(res_tr, obs_tr_by, ts)
  ml_cur <- ex_tr$mlist; ok_cur <- ex_tr$ok
  clusterExport(cl, varlist = c("ml_cur", "ok_cur"), envir = environment())
  bay_tr <- do.call(rbind, parLapply(cl, ok_cur, function(k) {
    mk <- ml_cur[[k]]; fit_fb_destere(mk$t, mk$y, mk$c, mk$lm, mk$amt, sp, T1_h, T2_h)
  }))
  EC_tr <- bay_tr[, paste0("EC", seq_along(ts)), drop = FALSE]
  X_tr_all <- build_destere_features(ex_tr$OC, EC_tr, bay_tr, ex_tr$df, ts)
  sds <- apply(X_tr_all, 2, sd); keep_c <- which(is.finite(sds) & sds > 1e-8)
  X_tr <- X_tr_all[, keep_c, drop = FALSE]
  y_tr <- log(ex_tr$df$AUC_logdown / pmax(bay_tr[, "auc_fb_med"], 0.1))
  set.seed(2026)
  up <- sample(unique(ex_tr$df$ID))
  pf <- setNames(rep(1:10, length.out = length(up)), as.character(up))
  fid_tr <- unname(pf[as.character(ex_tr$df$ID)])
  best_cvm <- Inf; best_al <- NA_real_; best_fit <- NULL
  for (al in c(0, 0.25, 0.5, 0.75, 1)) {
    cv_g <- glmnet::cv.glmnet(X_tr, y_tr, alpha = al, foldid = fid_tr, standardize = TRUE)
    if (min(cv_g$cvm) < best_cvm) { best_cvm <- min(cv_g$cvm); best_al <- al; best_fit <- cv_g }
  }
  tab_alpha[[ns]] <- tibble(Schema = ns, n_occ = nrow(ex_tr$df), alpha_selected = best_al,
                            lambda_min = best_fit$lambda.min, cvm_min = best_cvm)
}
stopCluster(cl)
tab_alpha <- bind_rows(tab_alpha)
write_csv(tab_alpha, file.path(dossier_dest, "04_alpha_selected_on_training.csv"))
afficher_bloc(tab_alpha, "4. ALPHA SELECTED ON THE DEVELOPMENT SET (frozen in script 10: 1.0 and 0.5)")
  }), finally = stop_log(log_con))
}
