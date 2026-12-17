# =============================================================================
# 14_legacy_earlier_sampler_15LSS - Earlier sampler and 15 frozen LSS (superseded, sensitivity only)
# -----------------------------------------------------------------------------
# First evaluation on held-out patients (synthesis V2): ML on 15 frozen LSS and
# Bayesian estimators with the earlier sampler (3,000 Student-t draws, approximate
# periodic tail, no MCMC fallback). Superseded by scripts 09-12; kept because the
# manuscript reports the earlier-sampler results as a sensitivity analysis.
# Source: ML_MYFO_NOV_26.Rmd, chunks "ETAPE 4A" and "ETAPE 4B"
# This is a verbatim port of the original notebook chunk. Only input/output
# paths were adapted (lines marked "[ported: ...]"); outputs are written to the
# run folder. The code runs inside local() so that its helper functions cannot
# mask the shared library used by the main evaluation scripts.
# =============================================================================
source("analysis/00_setup.R")
if (!isTRUE(RUN_LEGACY_EARLIER_SAMPLER)) {
  message("RUN_LEGACY_EARLIER_SAMPLER = FALSE in config/config.R: 14_legacy_earlier_sampler_15LSS skipped.")
} else {
  # Simulations and frozen LSS: from this run if the ML development was re-run, otherwise the frozen folder
  ML_DIR_IN <- if (dir.exists(file.path(DIR_DEV, "ml", "step3_LSS_optimisation"))) file.path(DIR_DEV, "ml") else file.path(DIR_WORK, "ML_full_Sayadi_workflow")
  log_con <- start_log("14_legacy_earlier_sampler_15LSS")
  tryCatch(local({
# ---- Step 4A: frozen ML on held-out patients (15 LSS) ----
local({
if (requireNamespace("conflicted", quietly = TRUE)) {
  conflicted::conflicts_prefer(
    stringr::fixed,
    dplyr::filter,
    dplyr::select,
    dplyr::slice,
    stats::predict
  )
}

lire_mlx <- function(fichier) {
  lignes <- readLines(fichier, n = 5, warn = FALSE)
  seps   <- c(",", ";", "\t")
  sep    <- seps[which.max(stringr::str_count(lignes[1], stringr::fixed(seps)))]
  df_out <- readr::read_delim(fichier, delim = sep, col_types = readr::cols(.default = "c"),
                              trim_ws = TRUE, show_col_types = FALSE)
  names(df_out) <- sub("^\ufeff", "", gsub("\\s+", "", names(df_out)))
  df_out
}


# ============================================================
# ETAPE 4A : VALIDATION EXTERNE INDEPENDANTE DES 15 LSS ML FIGEES
#   - Algorithme principal fige : SVM_RBF (entraine sur Noisy10_LOQ, n = 5 778)
#   - Sensibilites : SVM_RBF (Noiseless), Reg_XGBoost (Noisy10_LOQ), AUC lineaire
#   - Classification clinique : seuillage AUC continue (30-60, <30, 3 classes)
#     + classifieurs binaires SVM-RBF dedies (30-60 et <30, a la Sayadi et al.)
#   - Double evaluation externe : vraies DV (principale) + 203 IPRED S12
#   - Volet 3 hors routine (1-2-4-7h, 2-5-8h, 0.3-2-4h, 0.3-6h) sur 203 IPRED S12
# ============================================================
req_pkgs <- c("tidyverse", "parallel", "kernlab", "xgboost")
miss_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs) > 0) {
  stop("Packages manquants : ", paste(miss_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(parallel)
  library(kernlab)
  library(xgboost)
})

set.seed(2026)

# ============================================================
# 0. CONFIGURATION, CHEMINS ET JOURNAL D'EXECUTION
# ============================================================
chemin_onedrive <- DIR_RAW_DATA   # [ported: path adapted]
dossier_etape4  <- DIR_WORK   # [ported: path adapted]
dossier_ml      <- ML_DIR_IN   # [ported: path adapted]
dossier_s1      <- file.path(dossier_ml, "step1_simulations")
dossier_s3      <- file.path(dossier_ml, "step3_LSS_optimisation")
dossier_s4a     <- file.path(DIR_LEGACY, "step4A_external_ML")   # [ported: path adapted]
if (!dir.exists(dossier_s4a)) dir.create(dossier_s4a, recursive = TRUE)

f_test      <- F_TEST_RICH   # [ported: path adapted]
f_s12_pop   <- F_S12_POP   # [ported: path adapted]
f_noisy10   <- file.path(dossier_s1, "S1_sim_clean_noisy10_LOQ.rds")
f_noiseless <- file.path(dossier_s1, "S1_sim_clean_noiseless.rds")
f_frozen    <- file.path(dossier_s3, "S3_frozen_LSS_objects.rds")
f_log       <- file.path(dossier_s4a, "S4A_execution_log.txt")

for (fp in c(f_test, f_s12_pop, f_noisy10, f_noiseless, f_frozen)) {
  if (!file.exists(fp)) stop("Fichier requis introuvable : ", fp)
}

log_lines <- character(0)
log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste0(..., collapse = ""))
  message(msg)
  log_lines <<- c(log_lines, msg)
}

n_cores <- max(1L, min(detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
if (!is.finite(n_cores) || n_cores < 1L) n_cores <- 2L
log_msg("Demarrage Etape 4A (Validation externe ML) | Coeurs : ", n_cores)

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

parse_lss_times <- function(s) as.numeric(strsplit(sub("h$", "", s), "-")[[1]])

# ============================================================
# 1. NETTOYAGE PRE-SPECIFIE DE LA COHORTE EXTERNE (n = 203, 113 PATIENTS)
#    ET EXTRACTION DES 203 PROFILS IPRED S12 (0, 0.3, 1..8 h)
# ============================================================
te_raw <- lire_mlx(f_test)
c_id   <- trouver_col(names(te_raw), c("#ID", "ID"))
te_clean <- te_raw %>%
  mutate(
    ID   = num_safe(.data[[c_id]]),
    OCC  = num_safe(OCC),
    TIME = num_safe(TIME),
    DV   = num_safe(DV),
    MDV  = num_safe(MDV),
    AGE  = if ("X_AGE" %in% names(.)) num_safe(X_AGE) else NA_real_,
    CENS = if ("CENS" %in% names(.)) as.integer(trimws(as.character(CENS)) == "1") else 0L,
    AMT  = num_safe(AMT),
    PG_n = num_safe(X_postgreffe),
    IND_raw = trimws(as.character(X_indication)),
    SEX_raw = trimws(as.character(X_SEX)),
    CIC_bin = as.integer(trimws(as.character(X_COT_CICLO)) == "1")
  ) %>%
  filter(!(ID == 291 & OCC == 1)) %>%
  mutate(
    SEX_raw        = ifelse(ID == 392 & OCC == 2, "0", SEX_raw),
    PG_early_clean = ifelse(IND_raw == "4" | is.na(PG_n), 0, exp(-pmax(PG_n, 0) / 60)),
    IND_clean      = case_when(IND_raw == "1" ~ "0_Rein", IND_raw == "2" ~ "1_Foie",
                               IND_raw == "3" ~ "2_CoeurPoumon", TRUE ~ "3_Autre"),
    SEX_0          = ifelse(SEX_raw == "0", "1_Sex0", "0_Ref"),
    COT_ciclo      = ifelse(CIC_bin == 1L, "1_Ciclo", "0_NonCiclo")
  )

obs_te_nca <- te_clean %>%
  filter(MDV == 0, !is.na(DV), !is.na(TIME), TIME >= 0) %>%
  mutate(DV_eff = ifelse(CENS == 1L, DV / 2, DV))
obs_te_mod <- obs_te_nca %>% filter(TIME <= 12.25)

calc_nca_both <- function(t_v, c_v, ii = 12) {
  o <- order(t_v); t_v <- t_v[o]; c_v <- c_v[o]
  has_c0 <- any(abs(t_v) <= 1e-4)
  if (max(t_v) > ii + 1e-4) {
    i_hi <- which(t_v > ii + 1e-4)[1]; i_lo <- i_hi - 1
    c_12 <- exp(log(c_v[i_lo]) + (log(c_v[i_hi]) - log(c_v[i_lo])) * (ii - t_v[i_lo]) / (t_v[i_hi] - t_v[i_lo]))
    t_v <- c(t_v[seq_len(i_lo)], ii); c_v <- c(c_v[seq_len(i_lo)], c_12)
  }
  t_last <- max(t_v); c0_v <- if (has_c0) c_v[1] else c_v[length(c_v)]
  tc <- t_v; cc <- c_v
  if (!has_c0) { tc <- c(0, tc); cc <- c(c0_v, cc) }
  if (t_last < ii - 1e-4) { tc <- c(tc, ii); cc <- c(cc, c0_v) }
  dt <- diff(tc); c1 <- cc[-length(cc)]; c2 <- cc[-1]
  slin <- 0.5 * dt * (c1 + c2)
  sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
  tibble(AUC_logdown = sum(sld), AUC_lin = sum(slin), t_last = t_last, has_c0 = has_c0)
}

meta_te <- te_clean %>%
  group_by(ID, OCC) %>%
  summarise(
    AMT            = first(AMT[!is.na(AMT) & AMT > 0]),
    AGE            = first(AGE[!is.na(AGE)]),
    IND_raw        = first(IND_raw[!is.na(IND_raw)]),
    CIC_bin        = first(CIC_bin[!is.na(CIC_bin)]),
    PG_early_clean = first(PG_early_clean),
    IND_clean      = first(IND_clean),
    SEX_0          = first(SEX_0),
    COT_ciclo      = first(COT_ciclo),
    .groups        = "drop"
  )

res_te <- obs_te_nca %>%
  group_by(ID, OCC) %>%
  reframe(calc_nca_both(TIME, DV_eff, ii = 12)) %>%
  left_join(meta_te, by = c("ID", "OCC")) %>%
  filter(!is.na(AMT), AUC_logdown > 0) %>%
  arrange(ID, OCC)

obs_te_by_occ <- obs_te_mod %>%
  semi_join(res_te, by = c("ID", "OCC")) %>%
  mutate(key = paste(ID, OCC, sep = "_")) %>%
  group_split(key) %>%
  setNames(map_chr(., ~ .x$key[1]))

log_msg("Cohorte externe nettoyee : n_occ = ", nrow(res_te),
        " | n_pat = ", n_distinct(res_te$ID),
        " | n_obs (<=12.25h) = ", nrow(obs_te_mod))

# --- Chargement S12 fige pour generer les 203 profils IPRED sur la grille 10 temps ---
chol_safe <- function(M) {
  ev <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
  ev$vectors %*% diag(sqrt(pmax(ev$values, 1e-8)), nrow = nrow(M)) %*% t(ev$vectors)
}
dp <- lire_mlx(f_s12_pop)
pv <- setNames(num_safe(dp[[2]]), dp[[1]])
p8 <- c("CL_F", "beta", "d_alpha", "u_fa", "u_f1", "u_t1", "sh2", "db2")
pop8 <- setNames(vapply(paste0(p8, "_pop"), function(nm) pv[[nm]], numeric(1)), p8)
om8  <- setNames(vapply(paste0("omega_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
ga8  <- setNames(vapply(paste0("gamma_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
idx_R <- which((om8 > 0) | (ga8 > 0)); n_r <- length(idx_R)
Sig   <- diag(om8[idx_R]^2 + ga8[idx_R]^2, nrow = n_r, ncol = n_r)

sp_s12 <- list(
  db1_fix = 20, log_pop = log(pop8), betas_cl = pv[grep("^beta_CL_F_", names(pv))],
  a_err = pv[["a"]], idx_R = unname(idx_R), idx_ut1_in_R = which(names(idx_R) == "u_t1"),
  Sig_inv = solve(Sig), L_sig = chol_safe(Sig)
)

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

fit_map_s12_par <- function(t_obs, y_obs, cens_obs, log_mu, amt, sp) {
  idx_R <- sp$idx_R; idx_ut1 <- sp$idx_ut1_in_R; Sig_inv <- sp$Sig_inv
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
  gv <- vapply(grid_u, function(u0) { e0 <- numeric(n_r); e0[idx_ut1] <- u0; obj_fn(e0) }, numeric(1))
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
  lp_m <- log_mu; lp_m[idx_R] <- lp_m[idx_R] + eta_map
  exp(lp_m)
}

log_msg("Generation des 203 profils IPRED S12 sur la grille 10 temps (0, 0.3, 1..8 h)...")
lm_te <- lapply(seq_len(nrow(res_te)), function(k) get_lm_s12(res_te[k, ], sp_s12))

cl <- makeCluster(n_cores)
clusterEvalQ(cl, {
  suppressPackageStartupMessages({
    library(kernlab)
    library(xgboost)
  })
})
on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)

clusterExport(cl, varlist = c("res_te", "obs_te_by_occ", "lm_te", "sp_s12", "fit_map_s12_par"), envir = environment())
pm_te_map <- do.call(rbind, parLapply(cl, seq_len(nrow(res_te)), function(k) {
  sub <- obs_te_by_occ[[paste(res_te$ID[k], res_te$OCC[k], sep = "_")]]
  fit_map_s12_par(sub$TIME, sub$DV, sub$CENS, lm_te[[k]], res_te$AMT[k], sp_s12)
}))

t_grid10 <- c(0, 0.3, 1, 2, 3, 4, 5, 6, 7, 8)
IPRED_mat <- matrix(NA_real_, nrow = nrow(res_te), ncol = length(t_grid10))
for (j in seq_along(t_grid10)) {
  cj <- cc_sup_mono_t(t_grid10[j], pm_te_map, res_te$AMT)
  # Regle LOQ coherente avec DV_eff et Noisy10_LOQ : < 0.5 -> 0.25 mg/L
  IPRED_mat[, j] <- ifelse(cj < 0.5, 0.25, cj)
}
colnames(IPRED_mat) <- paste0("C", t_grid10)
df_te_ipred203 <- bind_cols(res_te, as_tibble(IPRED_mat))

# ============================================================
# 2. FONCTIONS ML (IDENTIQUES A L'ETAPE 3) ET METRIQUES EXTERNES
# ============================================================
build_X_mat <- function(df, times_vec) {
  ts <- sort(times_vec)
  t_cols <- paste0("C", ts)
  C_mat <- as.matrix(df[, t_cols, drop = FALSE])
  C_pos <- pmax(C_mat, 0.25)
  K <- ncol(C_mat)

  feat <- list(AMT = df$AMT, log_AMT = log(df$AMT))
  for (j in seq_len(K)) {
    tj <- gsub("\\.", "p", as.character(ts[j]))
    feat[[paste0("C_", tj)]]    <- C_mat[, j]
    feat[[paste0("logC_", tj)]] <- log(C_pos[, j])
  }
  if (K >= 2) {
    for (a in seq_len(K - 1)) {
      for (b in (a + 1):K) {
        ta <- gsub("\\.", "p", as.character(ts[a]))
        tb <- gsub("\\.", "p", as.character(ts[b]))
        feat[[paste0("dC_", tb, "_", ta)]]  <- C_mat[, b] - C_mat[, a]
        feat[[paste0("lrC_", tb, "_", ta)]] <- pmax(pmin(log(C_pos[, b] / C_pos[, a]), 4.0), -4.0)
      }
    }
    dt_s  <- diff(ts)
    auc_p <- rowSums(sweep(0.5 * (C_mat[, -K, drop = FALSE] + C_mat[, -1, drop = FALSE]), 2, dt_s, "*"))
    feat[["auc_part"]]     <- auc_p
    feat[["log_auc_part"]] <- log(pmax(auc_p, 0.25))
  }
  M <- do.call(cbind, feat)
  M[!is.finite(M)] <- 0
  M
}

scale_fold <- function(X_tr, X_te, clip_z = 8.0) {
  mu  <- colMeans(X_tr)
  sds <- apply(X_tr, 2, sd)
  keep <- which(is.finite(sds) & sds > 1e-8)
  Xtr_s <- scale(X_tr[, keep, drop = FALSE], center = mu[keep], scale = sds[keep])
  Xte_s <- scale(X_te[, keep, drop = FALSE], center = mu[keep], scale = sds[keep])
  Xtr_s <- pmax(pmin(Xtr_s, clip_z), -clip_z)
  Xte_s <- pmax(pmin(Xte_s, clip_z), -clip_z)
  list(X_tr = Xtr_s, X_te = Xte_s)
}

fit_pred_svm_reg <- function(X_tr, y_tr, X_te, hp) {
  sc <- scale_fold(X_tr, X_te)
  mod <- kernlab::ksvm(
    x = sc$X_tr, y = y_tr, type = "eps-svr", kernel = "rbfdot",
    kpar = list(sigma = hp$sigma_v), C = hp$cost_v, epsilon = hp$eps_v, scaled = FALSE
  )
  exp(as.numeric(kernlab::predict(mod, sc$X_te)))
}

fit_pred_xgb_reg <- function(X_tr, y_tr, X_te, hp) {
  dtr <- xgboost::xgb.DMatrix(data = X_tr, label = y_tr)
  dte <- xgboost::xgb.DMatrix(data = X_te)
  par <- list(
    objective = "reg:squarederror", max_depth = as.integer(hp$max_depth),
    min_child_weight = hp$min_child, eta = hp$eta,
    subsample = 0.75, colsample_bytree = 0.75, lambda = 2, nthread = 1L
  )
  mod <- xgboost::xgb.train(params = par, data = dtr, nrounds = as.integer(hp$nrounds), verbose = 0)
  exp(as.numeric(predict(mod, dte)))
}

fit_pred_svm_bin <- function(X_tr, y_fac, pos_level, X_te, hp) {
  sc <- scale_fold(X_tr, X_te)
  set.seed(2026)
  mod <- kernlab::ksvm(
    x = sc$X_tr, y = y_fac, type = "C-svc", kernel = "rbfdot",
    kpar = list(sigma = hp$sigma_v), C = hp$cost_v, prob.model = TRUE, scaled = FALSE
  )
  pr_mat <- tryCatch(kernlab::predict(mod, sc$X_te, type = "probabilities"), error = function(e) NULL)
  cl_vec <- as.character(kernlab::predict(mod, sc$X_te, type = "response"))
  prob_p <- if (!is.null(pr_mat) && pos_level %in% colnames(pr_mat)) as.numeric(pr_mat[, pos_level]) else as.numeric(cl_vec == pos_level)
  list(prob = prob_p, pred_pos = as.integer(cl_vec == pos_level))
}

# Bootstrap en grappes patient (2 000 repetitions) pour IC 95% externes
calc_ext_reg_metrics <- function(pred, ref, id_v, lbl, B = 2000L) {
  ok <- is.finite(pred) & is.finite(ref) & pred > 0 & ref > 0
  p <- pred[ok]; r <- ref[ok]; ids <- id_v[ok]
  pe <- (p - r) / r
  by_id <- split(seq_along(p), ids); np <- length(by_id)
  set.seed(2026)
  br <- numeric(B); bo <- numeric(B)
  for (b in seq_len(B)) {
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    br[b] <- 100 * sqrt(mean(pe[ix]^2))
    bo[b] <- 100 * mean(abs(pe[ix]) > 0.20)
  }
  bind_cols(lbl, tibble(
    n_occ      = length(p),
    n_pat      = np,
    rho        = round(cor(p, r, method = "spearman"), 3),
    rMPE_pct   = round(100 * mean(pe), 2),
    rMSE_sq    = round(mean(pe^2), 5),
    rRMSE_pct  = round(100 * sqrt(mean(pe^2)), 2),
    rRMSE_IC95 = sprintf("%.2f [%.2f ; %.2f]", 100 * sqrt(mean(pe^2)), quantile(br, 0.025), quantile(br, 0.975)),
    MdAPE_pct  = round(100 * median(abs(pe)), 2),
    out20_pct  = round(100 * mean(abs(pe) > 0.20), 1),
    out20_IC95 = sprintf("%.1f [%.1f ; %.1f]", 100 * mean(abs(pe) > 0.20), quantile(bo, 0.025), quantile(bo, 0.975))
  ))
}

calc_auroc <- function(prob, y_bin) {
  ok <- is.finite(prob) & !is.na(y_bin)
  p <- prob[ok]; y <- as.integer(y_bin[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  rk <- rank(p)
  (sum(rk[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

calc_bin_metrics <- function(pred_pos, ref_pos, prob_pos = NULL, lbl) {
  tp <- sum(pred_pos == 1L & ref_pos == 1L)
  tn <- sum(pred_pos == 0L & ref_pos == 0L)
  fp <- sum(pred_pos == 1L & ref_pos == 0L)
  fn <- sum(pred_pos == 0L & ref_pos == 1L)
  N  <- tp + tn + fp + fn
  se <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  sp <- if ((tn + fp) > 0) tn / (tn + fp) else NA_real_
  ppv <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
  npv <- if ((tn + fn) > 0) tn / (tn + fn) else NA_real_
  acc <- (tp + tn) / N
  bal <- 0.5 * (se + sp)
  po  <- acc
  pe  <- ((tp + fp) * (tp + fn) + (tn + fn) * (tn + fp)) / (N^2)
  kap <- if (abs(1 - pe) > 1e-9) (po - pe) / (1 - pe) else NA_real_
  auroc <- if (!is.null(prob_pos)) calc_auroc(prob_pos, ref_pos) else NA_real_
  brier <- if (!is.null(prob_pos)) mean((prob_pos - ref_pos)^2, na.rm = TRUE) else NA_real_

  bind_cols(lbl, tibble(
    n_occ = N, TP = tp, TN = tn, FP = fp, FN = fn,
    Acc_pct = round(100 * acc, 1), Sens_pct = round(100 * se, 1), Spec_pct = round(100 * sp, 1),
    PPV_pct = round(100 * ppv, 1), NPV_pct = round(100 * npv, 1),
    BalAcc_pct = round(100 * bal, 1), Kappa = round(kap, 3),
    AUROC = round(auroc, 3), Brier = round(brier, 4)
  ))
}

calc_3class_metrics <- function(pred_auc, ref_auc, lbl) {
  cls <- function(x) factor(ifelse(x < 30, "<30", ifelse(x <= 60, "30-60", ">60")), levels = c("<30", "30-60", ">60"))
  M <- as.matrix(table(Pred = cls(pred_auc), Ref = cls(ref_auc)))
  N <- sum(M); Po <- M / N; Pe <- outer(rowSums(Po), colSums(Po))
  W <- matrix(c(1, 0.5, 0, 0.5, 1, 0.5, 0, 0.5, 1), 3, 3)
  kw <- (sum(W * Po) - sum(W * Pe)) / (1 - sum(W * Pe))
  bind_cols(lbl, tibble(
    n_occ = N,
    Acc3_pct = round(100 * sum(diag(M)) / N, 1),
    Weighted_Kappa_3cls = round(kw, 3),
    Err_Maj_pct = round(100 * (M[1, 3] + M[3, 1]) / N, 1)
  ))
}

# Extraction des vraies DV externes (+/- 15 min) pour une LSS donnee
extract_real_dv_lss <- function(df_te, obs_list, ts) {
  ts <- sort(ts)
  ok_k <- integer(0); C_rows <- list()
  for (k in seq_len(nrow(df_te))) {
    sub <- obs_list[[paste(df_te$ID[k], df_te$OCC[k], sep = "_")]]
    if (is.null(sub)) next
    pk <- integer(length(ts)); valid <- TRUE
    for (j in seq_along(ts)) {
      dt <- abs(sub$TIME - ts[j]); im <- which.min(dt)
      if (length(im) == 0 || dt[im] > 0.25 || im %in% pk[seq_len(j - 1)]) { valid <- FALSE; break }
      pk[j] <- im
    }
    if (valid) {
      ok_k <- c(ok_k, k)
      C_rows[[length(C_rows) + 1]] <- sub$DV_eff[pk]
    }
  }
  if (length(ok_k) == 0) return(NULL)
  C_mat <- do.call(rbind, C_rows)
  colnames(C_mat) <- paste0("C", ts)
  bind_cols(df_te[ok_k, ], as_tibble(C_mat))
}

# ============================================================
# 3. CHARGEMENT DES 5 778 PROFILS SIMULES ET DES 15 LSS FIGEES (+ 4 HORS ROUTINE)
# ============================================================
sim_noisy     <- readRDS(f_noisy10)
sim_noiseless <- readRDS(f_noiseless)
frz           <- readRDS(f_frozen)

lss15_df <- frz$frozen_table %>%
  filter(Algorithme == "SVM_RBF") %>%
  arrange(desc(n_pts), Rang_CV10)

hp_map <- frz$hp_frozen_map

# Construction de la liste des 19 LSS a evaluer (15 cliniques + 4 hors routine Volet 3)
lss_tasks <- lapply(seq_len(nrow(lss15_df)), function(i) {
  rw <- lss15_df[i, ]
  k_svm <- paste("SVM_RBF", rw$LSS, sep = "__")
  k_xgb <- paste("Reg_XGBoost", rw$LSS, sep = "__")
  hp_svm <- hp_map[[k_svm]]$hp
  hp_xgb <- if (k_xgb %in% names(hp_map)) {
    hp_map[[k_xgb]]$hp
  } else {
    # Hyperparametres regularises par defaut si LSS non presente dans Top15 XGB (ex. 1-3-4-8h, 0-3-8h)
    list(max_depth = if (rw$n_pts == 2) 3L else 5L, min_child = 15, eta = 0.03, nrounds = 280L)
  }
  list(
    Set = "Frozen_15_Clinical", n_pts = rw$n_pts, Rang_CV10 = rw$Rang_CV10,
    LSS = rw$LSS, Note = rw$Selection_Note, times = parse_lss_times(rw$LSS),
    hp_svm = hp_svm, hp_xgb = hp_xgb, eval_dv = TRUE
  )
})

off_4 <- list(
  list(n_pts = 4L, LSS = "1-2-4-7h", Note = "OffRoutine_Volet3"),
  list(n_pts = 3L, LSS = "2-5-8h",   Note = "OffRoutine_Volet3"),
  list(n_pts = 3L, LSS = "0.3-2-4h", Note = "OffRoutine_Fromage2024"),
  list(n_pts = 2L, LSS = "0.3-6h",   Note = "OffRoutine_Volet3")
)
for (idx_o in seq_along(off_4)) {
  oo <- off_4[[idx_o]]
  ts <- parse_lss_times(oo$LSS)
  p_est <- 2 + 2 * length(ts) + 2 * choose(length(ts), 2) + 2
  lss_tasks[[length(lss_tasks) + 1]] <- list(
    Set = "OffRoutine_4_IPRED", n_pts = oo$n_pts, Rang_CV10 = idx_o,
    LSS = oo$LSS, Note = oo$Note, times = ts,
    hp_svm = list(cost_v = 2.0, sigma_v = 0.8 / p_est, eps_v = 0.05),
    hp_xgb = list(max_depth = 4L, min_child = 15, eta = 0.03, nrounds = 350L),
    eval_dv = FALSE
  )
}

log_msg("Entrainement final sur les 5 778 profils simules & validation externe sur ", length(lss_tasks), " LSS...")

# Pre-extraction des jeux DV externes pour les 15 LSS cliniques (en sequentiel rapide)
dv_ext_list <- lapply(lss_tasks, function(tk) {
  if (!tk$eval_dv) return(NULL)
  extract_real_dv_lss(res_te, obs_te_by_occ, tk$times)
})

clusterExport(cl, varlist = c(
  "sim_noisy", "sim_noiseless", "df_te_ipred203", "lss_tasks", "dv_ext_list",
  "build_X_mat", "scale_fold", "fit_pred_svm_reg", "fit_pred_xgb_reg", "fit_pred_svm_bin"
), envir = environment())

t0_ml <- Sys.time()
pred_workers <- parLapply(cl, seq_along(lss_tasks), function(i) {
  tk <- lss_tasks[[i]]
  ts <- tk$times

  # Matrices d'entrainement simulees completes (n = 5 778)
  X_tr_n10 <- build_X_mat(sim_noisy, ts)
  X_tr_n0  <- build_X_mat(sim_noiseless, ts)
  y_tr_log <- log(sim_noisy$AUC_ref)
  y_bin3060 <- factor(ifelse(sim_noisy$AUC_ref >= 30 & sim_noisy$AUC_ref <= 60, "In_target_30_60", "Out_of_target"),
                      levels = c("In_target_30_60", "Out_of_target"))
  y_bin_u30 <- factor(ifelse(sim_noisy$AUC_ref < 30, "Under30", "GE30"),
                      levels = c("Under30", "GE30"))

  # 1) Evaluation IPRED203 (systematique pour les 19 LSS)
  X_ip <- build_X_mat(df_te_ipred203, ts)
  p_ip_svm_n10 <- fit_pred_svm_reg(X_tr_n10, y_tr_log, X_ip, tk$hp_svm)
  p_ip_svm_n0  <- fit_pred_svm_reg(X_tr_n0,  y_tr_log, X_ip, tk$hp_svm)
  p_ip_xgb_n10 <- fit_pred_xgb_reg(X_tr_n10, y_tr_log, X_ip, tk$hp_xgb)

  df_ip_out <- data.frame(
    Set = tk$Set, n_pts = tk$n_pts, Rang_CV10 = tk$Rang_CV10, LSS = tk$LSS, Note = tk$Note,
    ID = df_te_ipred203$ID, OCC = df_te_ipred203$OCC,
    AUC_logdown = df_te_ipred203$AUC_logdown, AUC_lin = df_te_ipred203$AUC_lin,
    Pred_SVM_Noisy10 = p_ip_svm_n10, Pred_SVM_Noiseless = p_ip_svm_n0, Pred_XGB_Noisy10 = p_ip_xgb_n10,
    stringsAsFactors = FALSE
  )

  # 2) Evaluation vraies DV (pour les 15 LSS cliniques) + Classifieurs binaires dedies
  df_dv_out <- NULL
  dv_sub <- dv_ext_list[[i]]
  if (!is.null(dv_sub) && nrow(dv_sub) >= 10) {
    X_dv <- build_X_mat(dv_sub, ts)
    p_dv_svm_n10 <- fit_pred_svm_reg(X_tr_n10, y_tr_log, X_dv, tk$hp_svm)
    p_dv_svm_n0  <- fit_pred_svm_reg(X_tr_n0,  y_tr_log, X_dv, tk$hp_svm)
    p_dv_xgb_n10 <- fit_pred_xgb_reg(X_tr_n10, y_tr_log, X_dv, tk$hp_xgb)

    bin_3060 <- fit_pred_svm_bin(X_tr_n10, y_bin3060, "In_target_30_60", X_dv, tk$hp_svm)
    bin_u30  <- fit_pred_svm_bin(X_tr_n10, y_bin_u30, "Under30",         X_dv, tk$hp_svm)

    df_dv_out <- data.frame(
      Set = tk$Set, n_pts = tk$n_pts, Rang_CV10 = tk$Rang_CV10, LSS = tk$LSS, Note = tk$Note,
      ID = dv_sub$ID, OCC = dv_sub$OCC,
      AUC_logdown = dv_sub$AUC_logdown, AUC_lin = dv_sub$AUC_lin,
      Pred_SVM_Noisy10   = p_dv_svm_n10,
      Pred_SVM_Noiseless = p_dv_svm_n0,
      Pred_XGB_Noisy10   = p_dv_xgb_n10,
      Prob_Bin3060_Ded   = bin_3060$prob,
      Pred_Bin3060_Ded   = bin_3060$pred_pos,
      Prob_Under30_Ded   = bin_u30$prob,
      Pred_Under30_Ded   = bin_u30$pred_pos,
      stringsAsFactors   = FALSE
    )
  }

  list(dv = df_dv_out, ipred = df_ip_out)
})
stopCluster(cl)
log_msg("Entrainement final & predictions externes termines en ",
        round(as.numeric(difftime(Sys.time(), t0_ml, units = "mins")), 2), " min.")

df_pred_dv    <- bind_rows(lapply(pred_workers, `[[`, "dv"))
df_pred_ipred <- bind_rows(lapply(pred_workers, `[[`, "ipred"))

# ============================================================
# 4. AGREGATION DES TABLEAUX DE PERFORMANCE EXTERNE (DV, IPRED, LINEAIRE, CLASSIF)
# ============================================================
log_msg("Calcul des metriques externes et intervalles de confiance bootstrap patient (2 000 rep.)...")

# Tableau 1 : Vraies DV (15 LSS cliniques x 3 variantes ML)
tab1_dv <- map_dfr(unique(df_pred_dv$LSS), function(lss_c) {
  sub <- df_pred_dv %>% filter(LSS == lss_c)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS", "Note")]
  bind_rows(
    calc_ext_reg_metrics(sub$Pred_SVM_Noisy10,   sub$AUC_logdown, sub$ID, mutate(meta, Modele_ML = "1_SVM_RBF_Noisy10_MAIN")),
    calc_ext_reg_metrics(sub$Pred_SVM_Noiseless, sub$AUC_logdown, sub$ID, mutate(meta, Modele_ML = "2_SVM_RBF_Noiseless_Sens")),
    calc_ext_reg_metrics(sub$Pred_XGB_Noisy10,   sub$AUC_logdown, sub$ID, mutate(meta, Modele_ML = "3_Reg_XGBoost_Noisy10_Sens"))
  )
}) %>% arrange(desc(n_pts), Rang_CV10, Modele_ML)

# Tableau 2 : Denominateur commun IPRED 203 (15 LSS cliniques + 4 hors routine)
tab2_ip <- map_dfr(unique(df_pred_ipred$LSS), function(lss_c) {
  sub <- df_pred_ipred %>% filter(LSS == lss_c)
  meta <- sub[1, c("Set", "n_pts", "Rang_CV10", "LSS", "Note")]
  bind_rows(
    calc_ext_reg_metrics(sub$Pred_SVM_Noisy10,   sub$AUC_logdown, sub$ID, mutate(meta, Modele_ML = "1_SVM_RBF_Noisy10_MAIN")),
    calc_ext_reg_metrics(sub$Pred_SVM_Noiseless, sub$AUC_logdown, sub$ID, mutate(meta, Modele_ML = "2_SVM_RBF_Noiseless_Sens")),
    calc_ext_reg_metrics(sub$Pred_XGB_Noisy10,   sub$AUC_logdown, sub$ID, mutate(meta, Modele_ML = "3_Reg_XGBoost_Noisy10_Sens"))
  )
}) %>% arrange(Set, desc(n_pts), Rang_CV10, Modele_ML)

# Tableau 3 : Sensibilite AUC lineaire (SVM_RBF_Noisy10 sur vraies DV)
tab3_lin <- map_dfr(unique(df_pred_dv$LSS), function(lss_c) {
  sub <- df_pred_dv %>% filter(LSS == lss_c)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS")]
  bind_rows(
    calc_ext_reg_metrics(sub$Pred_SVM_Noisy10, sub$AUC_logdown, sub$ID, mutate(meta, Reference = "1_LogDown")),
    calc_ext_reg_metrics(sub$Pred_SVM_Noisy10, sub$AUC_lin,     sub$ID, mutate(meta, Reference = "2_Lineaire"))
  )
}) %>% arrange(desc(n_pts), Rang_CV10, Reference)

# Tableau 4 : Classification clinique externe (30-60 binaire, <30 binaire, 3 classes)
tab4_cls <- map_dfr(unique(df_pred_dv$LSS), function(lss_c) {
  sub <- df_pred_dv %>% filter(LSS == lss_c)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS")]
  ref_3060 <- as.integer(sub$AUC_logdown >= 30 & sub$AUC_logdown <= 60)
  ref_u30  <- as.integer(sub$AUC_logdown < 30)
  pr_c_3060 <- as.integer(sub$Pred_SVM_Noisy10 >= 30 & sub$Pred_SVM_Noisy10 <= 60)
  pr_c_u30  <- as.integer(sub$Pred_SVM_Noisy10 < 30)

  m3 <- calc_3class_metrics(sub$Pred_SVM_Noisy10, sub$AUC_logdown, meta)

  bind_rows(
    calc_bin_metrics(pr_c_3060,            ref_3060, NULL,                 mutate(meta, Tache = "1_Target_30_60", Approche = "Seuillage_AUC_continue")),
    calc_bin_metrics(sub$Pred_Bin3060_Ded, ref_3060, sub$Prob_Bin3060_Ded, mutate(meta, Tache = "1_Target_30_60", Approche = "Classifieur_SVM_dedie")),
    calc_bin_metrics(pr_c_u30,             ref_u30,  NULL,                 mutate(meta, Tache = "2_Underexp_lt30", Approche = "Seuillage_AUC_continue")),
    calc_bin_metrics(sub$Pred_Under30_Ded, ref_u30,  sub$Prob_Under30_Ded, mutate(meta, Tache = "2_Underexp_lt30", Approche = "Classifieur_SVM_dedie"))
  ) %>%
    left_join(select(m3, LSS, Acc3_pct, Weighted_Kappa_3cls, Err_Maj_pct), by = "LSS")
}) %>% arrange(desc(n_pts), Rang_CV10, Tache, Approche)

# ============================================================
# 5. SAUVEGARDES ET PONT VERS L'ETAPE 4B
# ============================================================
write_csv(tab1_dv,  file.path(dossier_s4a, "S4A_Table1_ExtVal_15LSS_RealDV_Main_and_Sens.csv"))
write_csv(tab2_ip,  file.path(dossier_s4a, "S4A_Table2_ExtVal_15LSS_IPRED203_and_OffRoutine.csv"))
write_csv(tab3_lin, file.path(dossier_s4a, "S4A_Table3_ExtVal_Sensitivity_LinearAUC.csv"))
write_csv(tab4_cls, file.path(dossier_s4a, "S4A_Table4_ExtVal_Classification_Binary_and_3Class.csv"))

saveRDS_safe(list(
  res_te         = res_te,
  obs_te_by_occ  = obs_te_by_occ,
  df_te_ipred203 = df_te_ipred203,
  lss15_df       = lss15_df,
  df_pred_dv     = df_pred_dv,
  df_pred_ipred  = df_pred_ipred,
  sp_s12         = sp_s12
), file.path(dossier_s4a, "S4A_external_predictions_and_IPRED203.rds"))

log_msg("Etape 4A terminee avec succes. Sorties dans : ", dossier_s4a)
writeLines_safe(log_lines, f_log)

# Affichage console des tableaux cles
afficher_bloc(tab1_dv %>% filter(Modele_ML == "1_SVM_RBF_Noisy10_MAIN"),
              "1A. VALIDATION EXTERNE PRINCIPALE (VRAIES DV) - SVM_RBF_Noisy10 (15 LSS FIGEES)")
afficher_bloc(tab1_dv %>% select(n_pts, Rang_CV10, LSS, Modele_ML, n_occ, rMPE_pct, rRMSE_pct, MdAPE_pct, out20_pct),
              "1B. SENSIBILITE VRAIES DV : SVM Noisy10 vs SVM Noiseless vs Reg_XGBoost")
afficher_bloc(tab2_ip %>% filter(Modele_ML == "1_SVM_RBF_Noisy10_MAIN"),
              "2. VALIDATION EXTERNE SUR 203 IPRED S12 (15 LSS CLINIQUES + 4 HORS ROUTINE VOLET 3)")
afficher_bloc(tab3_lin,
              "3. SENSIBILITE REFERENCE AUC LOG-DOWN VS TRAPEZE LINEAIRE (VRAIES DV, SVM_RBF)")
afficher_bloc(tab4_cls,
              "4. CLASSIFICATION CLINIQUE EXTERNE (30-60 BINAIRE, <30 BINAIRE & 3 CLASSES)")
})

# ---- Step 4B: earlier Bayesian sampler (3,000 draws, approximate tail) vs ML ----
local({
# ============================================================
# ETAPE 4B : ESTIMATEURS BAYESIENS (FULL BAYES S12 + 4 MAP-BE)
#            SUR LES 15 LSS FIGEES, TESTS BOOTSTRAP PATIENT
#            ET FIGURES FINALES QUALITE PUBLICATION (ggplot2)
# ============================================================
suppressPackageStartupMessages({
  library(tidyverse)
  library(parallel)
})

if (requireNamespace("conflicted", quietly = TRUE)) {
  conflicted::conflicts_prefer(
    stringr::fixed,
    dplyr::filter,
    dplyr::select,
    dplyr::slice,
    stats::predict
  )
}

set.seed(2026)

# ============================================================
# 0. CONFIGURATION, CHEMINS ET JOURNAL D'EXECUTION
# ============================================================
dossier_etape4 <- DIR_WORK   # [ported: path adapted]
dossier_ml     <- ML_DIR_IN   # [ported: path adapted]
dossier_s4a    <- file.path(DIR_LEGACY, "step4A_external_ML")   # [ported: path adapted]
dossier_s4b    <- file.path(DIR_LEGACY, "step4B_external_Bayes_vs_ML")   # [ported: path adapted]
if (!dir.exists(dossier_s4b)) dir.create(dossier_s4b, recursive = TRUE)

f_s4a_rds <- file.path(dossier_s4a, "S4A_external_predictions_and_IPRED203.rds")
f_log     <- file.path(dossier_s4b, "S4B_execution_log.txt")
if (!file.exists(f_s4a_rds)) stop("Sortie de l'Etape 4A introuvable : ", f_s4a_rds)

# Erreur residuelle log-normale de de Winter et al. (2008) pour MAP-BE
# (myfo_winter.Rmd fixait SIGMA = 1e-6 pour la simulation sans bruit uniquement)
sigma_log_winter <- 0.40

log_lines <- character(0)
log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste0(..., collapse = ""))
  message(msg)
  log_lines <<- c(log_lines, msg)
}

n_cores <- max(1L, min(detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
if (!is.finite(n_cores) || n_cores < 1L) n_cores <- 2L
log_msg("Demarrage Etape 4B (Bayesien 4 modeles vs ML) | Coeurs : ", n_cores)

afficher_bloc <- function(df, titre) {
  options(width = 250)
  cat("\n============================================================\n")
  cat(titre, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}

parse_lss_times <- function(s) as.numeric(strsplit(sub("h$", "", s), "-")[[1]])

# Chargement des objets figes de l'Etape 4A
s4a            <- readRDS(f_s4a_rds)
res_te         <- s4a$res_te
obs_te_by_occ  <- s4a$obs_te_by_occ
df_te_ipred203 <- s4a$df_te_ipred203
lss15_df       <- s4a$lss15_df
df_pred_dv_ml  <- s4a$df_pred_dv
df_pred_ip_ml  <- s4a$df_pred_ipred
sp_s12         <- s4a$sp_s12

log_msg("Objets 4A charges : n_occ externe = ", nrow(res_te),
        " | n_pat = ", n_distinct(res_te$ID),
        " | LSS cliniques = ", nrow(lss15_df))

# ============================================================
# 1. SOLVEURS ANALYTIQUES EXACTS DES 4 MODELES PopPK
# ============================================================

# --- 1A. Modele 4 : S12_omB060_monoErr (MAP-BE + Full Bayesian Student-t 3 000 tirages) ---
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

fit_fb_s12_both <- function(t_obs, y_obs, cens_obs, log_mu, amt, sp, T1, T2, df_t = 5) {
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
  gv <- vapply(grid_u, function(u0) { e0 <- numeric(n_r); e0[idx_ut1] <- u0; obj_fn(e0) }, numeric(1))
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
  lp_m <- log_mu; lp_m[idx_R] <- lp_m[idx_R] + eta_map
  auc_map <- amt / exp(lp_m[1])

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

  loglik <- numeric(M_tot)
  for (j in seq_len(n_t)) {
    ccj <- cc_sup_mono_t(t_obs[j], pm, amt, db1_fix, tau = tau)
    z_j <- (log_y[j] - log(pmax(ccj, 1e-12))) / a_use
    loglik <- if (cens_obs[j] == 1L) loglik + pnorm(z_j, log.p = TRUE) else loglik - 0.5 * (z_j^2)
  }
  logw <- loglik + logp - logq
  logw[!is.finite(logw) | (apply(abs(eta_mat), 1, max) > 6.5)] <- -Inf
  if (all(!is.finite(logw))) return(c(auc_map = auc_map, auc_fb = auc_map))

  w <- exp(logw - max(logw)); w <- w / sum(w)
  v <- amt / pm[, 1]; ok <- is.finite(v) & v > 0
  if (!any(ok)) return(c(auc_map = auc_map, auc_fb = auc_map))
  w <- w[ok] / sum(w[ok]); v <- v[ok]; o <- order(v)
  c(auc_map = auc_map, auc_fb = v[o][which(cumsum(w[o]) >= 0.5)[1]])
}

# --- 1B. Solution analytique exacte 2 compartiments oral a l'etat d'equilibre (Winter & Chen) ---
cc_2cpt_ss <- function(t_obs, dose, CL, VC, Q, VP, KA, TLAG, tau = 12) {
  k10 <- CL / VC; k12 <- Q / VC; k21 <- Q / VP
  s_k <- k10 + k12 + k21
  p_k <- k10 * k21
  disc <- sqrt(max(s_k^2 - 4 * p_k, 1e-12))
  al <- 0.5 * (s_k + disc)
  be <- 0.5 * (s_k - disc)
  if (be <= 1e-8 || al <= be) return(rep(NA_real_, length(t_obs)))
  if (abs(KA - al) < 1e-4) KA <- al * 1.0002
  if (abs(KA - be) < 1e-4) KA <- be * 1.0002

  A <- (k21 - al) / ((KA - al) * (be - al))
  B <- (k21 - be) / ((KA - be) * (al - be))
  C <- -(A + B)

  s0 <- (t_obs - TLAG) %% tau
  den_a  <- max(1 - exp(-al * tau), 1e-7)
  den_b  <- max(1 - exp(-be * tau), 1e-7)
  den_ka <- max(1 - exp(-KA * tau), 1e-7)

  cc <- (dose * KA / VC) * (
    A * exp(-al * s0) / den_a +
    B * exp(-be * s0) / den_b +
    C * exp(-KA * s0) / den_ka
  )
  pmax(cc, 1e-6)
}

# --- 1C. Modele 1 : MAP-BE de Winter et al. (2008) - melange exact 3 lag-times ---
fit_map_winter <- function(t_obs, y_obs, cens_obs, amt, sigma_log = 0.40) {
  om_v <- c(0.1521, 0.693, 0.475, 3.219, 1.5, 0.16)
  sd_v <- sqrt(om_v)
  lb <- pmax(-4 * sd_v, -6); ub <- pmin(4 * sd_v, 6)
  tv_alag <- c(0.95, 1.88, 4.83)
  p_mix   <- c(0.51, 0.32, 0.17)
  log_y   <- log(pmax(y_obs, 1e-12))
  has_c   <- any(cens_obs == 1L)

  best_val <- Inf; best_cl <- 16.0
  for (m in 1:3) {
    alag_base <- tv_alag[m]
    pen_mix   <- -2 * log(p_mix[m])
    obj_m <- function(eta) {
      CL   <- 16  * exp(eta[1]); VC <- 40  * exp(eta[2])
      Q    <- 22  * exp(eta[3]); VP <- 518 * exp(eta[4])
      KA   <- 3   * exp(eta[5]); AL <- alag_base * exp(eta[6])
      cc   <- cc_2cpt_ss(t_obs, amt, CL, VC, Q, VP, KA, AL, tau = 12)
      if (any(!is.finite(cc))) return(1e12)
      ll_o <- if (has_c) {
        ifelse(cens_obs == 1L, -2 * pnorm((log_y - log(cc)) / sigma_log, log.p = TRUE), ((log_y - log(cc)) / sigma_log)^2)
      } else ((log_y - log(cc)) / sigma_log)^2
      val <- sum(ll_o) + sum((eta^2) / om_v) + pen_mix
      if (!is.finite(val)) 1e12 else val
    }
    for (e6_0 in c(0.0, -0.5, 0.5)) {
      e0 <- c(0, 0, 0, 0, 0, e6_0)
      opt <- tryCatch({
        f1 <- nlminb(e0, obj_m, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120, rel.tol = 1e-6))
        list(par = f1$par, value = f1$objective)
      }, error = function(e) {
        f2 <- optim(e0, obj_m, method = "L-BFGS-B", lower = lb, upper = ub, control = list(maxit = 200))
        list(par = f2$par, value = f2$value)
      })
      if (is.finite(opt$value) && opt$value < best_val) {
        best_val <- opt$value
        best_cl  <- 16 * exp(opt$par[1])
      }
    }
  }
  amt / best_cl
}

# --- 1D. Modele 2 : MAP-BE Chen et al. (2018) - Modeling Group Final Table 4 ---
fit_map_chen <- function(t_obs, y_obs, cens_obs, amt_ecmps, ciclo_bin) {
  # Imputation par la mediane de la population Chen (75.4% sous CsA -> 1) si manquante
  cic <- if (is.na(ciclo_bin)) 1.0 else as.numeric(ciclo_bin)
  dose_mpa <- 0.936 * amt_ecmps
  cl_pop   <- 9.7 * exp(0.33 * cic)
  om_v     <- c(0.17331, 0.62321, 0.35791, 1.25173, 0.42241, 0.04601)
  sd_v     <- sqrt(om_v)
  lb <- pmax(-4 * sd_v, -6); ub <- pmin(4 * sd_v, 6)
  sigma_log <- sqrt(log(1 + 0.541^2)) # 0.5064 (Table 4 Modeling Group Final)
  log_y <- log(pmax(y_obs, 1e-12))
  has_c <- any(cens_obs == 1L)

  obj_c <- function(eta) {
    CL <- cl_pop * exp(eta[1]); VC <- 30.8 * exp(eta[2])
    Q  <- 24.0   * exp(eta[3]); VP <- 682  * exp(eta[4])
    KA <- 0.80   * exp(eta[5]); AL <- 0.88 * exp(eta[6])
    cc <- cc_2cpt_ss(t_obs, dose_mpa, CL, VC, Q, VP, KA, AL, tau = 12)
    if (any(!is.finite(cc))) return(1e12)
    ll_o <- if (has_c) {
      ifelse(cens_obs == 1L, -2 * pnorm((log_y - log(cc)) / sigma_log, log.p = TRUE), ((log_y - log(cc)) / sigma_log)^2)
    } else ((log_y - log(cc)) / sigma_log)^2
    val <- sum(ll_o) + sum((eta^2) / om_v)
    if (!is.finite(val)) 1e12 else val
  }

  best_val <- Inf; best_cl <- cl_pop
  for (e1_0 in c(0.0, -0.4, 0.4)) {
    e0 <- c(e1_0, 0, 0, 0, 0, 0)
    opt <- tryCatch({
      f1 <- nlminb(e0, obj_c, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120, rel.tol = 1e-6))
      list(par = f1$par, value = f1$objective)
    }, error = function(e) {
      f2 <- optim(e0, obj_c, method = "L-BFGS-B", lower = lb, upper = ub, control = list(maxit = 200))
      list(par = f2$par, value = f2$value)
    })
    if (is.finite(opt$value) && opt$value < best_val) {
      best_val <- opt$value
      best_cl  <- cl_pop * exp(opt$par[1])
    }
  }
  dose_mpa / best_cl
}

# --- 1E. Modele 3 : MAP-BE Fromage et al. (2024) - Double gamma Table 2 ---
integrale_gamma_scalar <- function(T_h, a, b, alpha) {
  d <- b - alpha
  if (!is.finite(a) || !is.finite(b) || !is.finite(alpha) || a <= 0 || alpha <= 0 || d <= 0.1) return(NA_real_)
  terme_cdf <- pgamma(b * T_h, shape = a, rate = 1)
  log_fin   <- a * log(b / d) - alpha * T_h + pgamma(d * T_h, shape = a, rate = 1, log.p = TRUE)
  if (!is.finite(log_fin) || log_fin > 500) return(NA_real_)
  max((terme_cdf - exp(log_fin)) / alpha, 0)
}

cc_fromage_vec <- function(t_obs, amt, C0, b1, b2, FAIV, alpha, a1 = 1280.97, a2 = 395.34, r = 0.79) {
  d1 <- b1 - alpha; d2 <- b2 - alpha
  if (d1 <= 0.2 || d2 <= 0.2 || alpha <= 1e-4) return(rep(NA_real_, length(t_obs)))
  out <- rep(C0, length(t_obs))
  pos <- t_obs > 0
  if (any(pos)) {
    tp <- t_obs[pos]
    l1 <- pgamma(d1 * tp, shape = a1, rate = 1, log.p = TRUE) + a1 * log(b1 / d1) - alpha * tp
    l2 <- pgamma(d2 * tp, shape = a2, rate = 1, log.p = TRUE) + a2 * log(b2 / d2) - alpha * tp
    if (any(!is.finite(l1)) || any(!is.finite(l2)) || any(l1 > 500) || any(l2 > 500)) return(rep(NA_real_, length(t_obs)))
    out[pos] <- C0 + (FAIV * amt / 100) * (r * exp(l1) + (1 - r) * exp(l2))
  }
  out
}

fit_map_fromage <- function(t_obs, y_obs, cens_obs, amt, ind_raw) {
  # Imputation par la categorie de reference (Rein/Foie = 0) si manquante
  beta_b2 <- if (is.na(ind_raw)) 0.0 else if (ind_raw == "3") 0.59 else if (ind_raw == "4") -0.17 else 0.0
  b2_pop  <- 95.69 * exp(beta_b2)
  # Ordre eta : C0, b1 (IIV+IOV), b2, FAIV, alpha
  om_v <- c(0.49^2, 0.92^2 + 1.08^2, 0.52^2, 0.12^2, 0.44^2)
  sd_v <- sqrt(om_v)
  lb <- pmax(-4 * sd_v, -5.5); ub <- pmin(4 * sd_v, 5.5)
  sigma_add <- 1.38
  has_c <- any(cens_obs == 1L)

  obj_f <- function(eta) {
    C0    <- 2.21   * exp(eta[1])
    b1    <- 418.42 * exp(eta[2])
    b2    <- b2_pop * exp(eta[3])
    FAIV  <- 7.87   * exp(eta[4])
    alpha <- 1.81   * exp(eta[5])
    cc    <- cc_fromage_vec(t_obs, amt, C0, b1, b2, FAIV, alpha)
    if (any(!is.finite(cc))) return(1e12)
    ll_o <- if (has_c) {
      ifelse(cens_obs == 1L, -2 * pnorm((y_obs - cc) / sigma_add, log.p = TRUE), ((y_obs - cc) / sigma_add)^2)
    } else ((y_obs - cc) / sigma_add)^2
    val <- sum(ll_o) + sum((eta^2) / om_v)
    if (!is.finite(val)) 1e12 else val
  }

  best_val <- Inf; best_eta <- numeric(5)
  for (e2_0 in c(-1.5, 0.0, 1.5)) {
    e0 <- c(0, e2_0, 0, 0, 0)
    opt <- tryCatch({
      f1 <- nlminb(e0, obj_f, lower = lb, upper = ub, control = list(eval.max = 200, iter.max = 120, rel.tol = 1e-6))
      list(par = f1$par, value = f1$objective)
    }, error = function(e) {
      f2 <- optim(e0, obj_f, method = "L-BFGS-B", lower = lb, upper = ub, control = list(maxit = 200))
      list(par = f2$par, value = f2$value)
    })
    if (is.finite(opt$value) && opt$value < best_val) {
      best_val <- opt$value
      best_eta <- opt$par
    }
  }

  C0    <- 2.21   * exp(best_eta[1])
  b1    <- 418.42 * exp(best_eta[2])
  b2    <- b2_pop * exp(best_eta[3])
  FAIV  <- 7.87   * exp(best_eta[4])
  alpha <- 1.81   * exp(best_eta[5])
  i1 <- integrale_gamma_scalar(12, 1280.97, b1, alpha)
  i2 <- integrale_gamma_scalar(12, 395.34,  b2, alpha)
  if (!is.finite(i1) || !is.finite(i2)) return(NA_real_)
  12 * C0 + (FAIV * amt / 100) * (0.79 * i1 + 0.21 * i2)
}

# ============================================================
# 2. EXTRACTION DES TACHES APPARIEES (15 LSS + 2 BENCHMARKS REF)
# ============================================================
extract_bayes_tasks_dv <- function(lss_str, df_te, obs_list, sp) {
  ts <- sort(parse_lss_times(lss_str))
  tasks <- list()
  for (k in seq_len(nrow(df_te))) {
    sub <- obs_list[[paste(df_te$ID[k], df_te$OCC[k], sep = "_")]]
    if (is.null(sub)) next
    pk <- integer(length(ts)); valid <- TRUE
    for (j in seq_along(ts)) {
      dt <- abs(sub$TIME - ts[j]); im <- which.min(dt)
      if (length(im) == 0 || dt[im] > 0.25 || im %in% pk[seq_len(j - 1)]) { valid <- FALSE; break }
      pk[j] <- im
    }
    if (valid) {
      tasks[[length(tasks) + 1]] <- list(
        LSS = lss_str, ID = df_te$ID[k], OCC = df_te$OCC[k],
        t = sub$TIME[pk], y = sub$DV[pk], c = sub$CENS[pk],
        amt = df_te$AMT[k], lm = get_lm_s12(df_te[k, ], sp),
        ciclo = df_te$CIC_bin[k], ind = df_te$IND_raw[k],
        auc_ld = df_te$AUC_logdown[k], auc_lin = df_te$AUC_lin[k]
      )
    }
  }
  tasks
}

extract_bayes_tasks_ipred <- function(lss_str, df_ip, sp) {
  ts <- sort(parse_lss_times(lss_str))
  t_cols <- paste0("C", ts)
  C_mat <- as.matrix(df_ip[, t_cols, drop = FALSE])
  lapply(seq_len(nrow(df_ip)), function(k) {
    yv <- as.numeric(C_mat[k, ])
    cv <- as.integer(yv <= 0.25001)
    y_mod <- ifelse(cv == 1L, 0.5, yv)
    list(
      LSS = lss_str, ID = df_ip$ID[k], OCC = df_ip$OCC[k],
      t = ts, y = y_mod, c = cv,
      amt = df_ip$AMT[k], lm = get_lm_s12(df_ip[k, ], sp),
      ciclo = df_ip$CIC_bin[k], ind = df_ip$IND_raw[k],
      auc_ld = df_ip$AUC_logdown[k], auc_lin = df_ip$AUC_lin[k]
    )
  })
}

# Tirages Student-t communs pour Full Bayesian S12 (identiques aux Rounds precedents)
n_r <- length(sp_s12$idx_R); df_t <- 5; set.seed(2026)
T1_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)
T2_h <- matrix(rnorm(1500 * n_r), 1500, n_r) / sqrt(rchisq(1500, df_t) / df_t)

cl <- makeCluster(n_cores)
on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)
clusterExport(cl, varlist = c(
  "sp_s12", "T1_h", "T2_h", "sigma_log_winter",
  "cc_sup_mono_t", "fit_fb_s12_both",
  "cc_2cpt_ss", "fit_map_winter", "fit_map_chen",
  "integrale_gamma_scalar", "cc_fromage_vec", "fit_map_fromage"
), envir = environment())

run_bayes_batch <- function(tasks_list, cl_obj) {
  res_l <- parLapply(cl_obj, tasks_list, function(tk) {
    s12_v <- fit_fb_s12_both(tk$t, tk$y, tk$c, tk$lm, tk$amt, sp_s12, T1_h, T2_h)
    w_v   <- fit_map_winter(tk$t, tk$y, tk$c, tk$amt, sigma_log = sigma_log_winter)
    c_v   <- fit_map_chen(tk$t, tk$y, tk$c, tk$amt, tk$ciclo)
    f_v   <- fit_map_fromage(tk$t, tk$y, tk$c, tk$amt, tk$ind)
    data.frame(
      LSS = tk$LSS, ID = tk$ID, OCC = tk$OCC,
      AUC_logdown = tk$auc_ld, AUC_lin = tk$auc_lin,
      Pred_FB_S12      = s12_v[["auc_fb"]],
      Pred_MAP_S12     = s12_v[["auc_map"]],
      Pred_MAP_Winter  = w_v,
      Pred_MAP_Chen    = c_v,
      Pred_MAP_Fromage = f_v,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(res_l)
}

# --- Execution sur Vraies DV : 15 LSS cliniques + 2 benchmarks de reference (0-2-4-6-8h, 0-2-4-6h) ---
lss_15_vec   <- lss15_df$LSS
lss_bench_dv <- unique(c(lss_15_vec, "0-2-4-6-8h", "0-2-4-6h"))

log_msg("Execution des 5 estimateurs bayesiens sur VRAIES DV (", length(lss_bench_dv), " LSS)...")
t0_b <- Sys.time()
tasks_dv_all <- unlist(lapply(lss_bench_dv, extract_bayes_tasks_dv,
                              df_te = res_te, obs_list = obs_te_by_occ, sp = sp_s12),
                       recursive = FALSE)
df_bayes_dv_all <- run_bayes_batch(tasks_dv_all, cl)
log_msg("Vraies DV bayesiennes terminees en ", round(as.numeric(difftime(Sys.time(), t0_b, units = "mins")), 2), " min.")

# --- Execution sur 203 IPRED S12 : 15 LSS cliniques ---
log_msg("Execution des 5 estimateurs bayesiens sur 203 IPRED S12 (15 LSS cliniques)...")
t0_ip <- Sys.time()
tasks_ip_all <- unlist(lapply(lss_15_vec, extract_bayes_tasks_ipred,
                              df_ip = df_te_ipred203, sp = sp_s12),
                       recursive = FALSE)
df_bayes_ip_all <- run_bayes_batch(tasks_ip_all, cl)
stopCluster(cl)
log_msg("IPRED 203 bayesiennes terminees en ", round(as.numeric(difftime(Sys.time(), t0_ip, units = "mins")), 2), " min.")

# ============================================================
# 3. FUSION STRICTE ML (ETAPE 4A) + BAYESIEN (ETAPE 4B)
# ============================================================
df_merged_dv <- df_pred_dv_ml %>%
  inner_join(
    dplyr::select(df_bayes_dv_all, LSS, ID, OCC,
                  Pred_FB_S12, Pred_MAP_S12, Pred_MAP_Winter, Pred_MAP_Chen, Pred_MAP_Fromage),
    by = c("LSS", "ID", "OCC")
  )

df_merged_ip <- df_pred_ip_ml %>%
  dplyr::filter(Set == "Frozen_15_Clinical") %>%
  inner_join(
    dplyr::select(df_bayes_ip_all, LSS, ID, OCC,
                  Pred_FB_S12, Pred_MAP_S12, Pred_MAP_Winter, Pred_MAP_Chen, Pred_MAP_Fromage),
    by = c("LSS", "ID", "OCC")
  )

if (nrow(df_merged_dv) != nrow(df_pred_dv_ml)) {
  warning("Ecart d'appariement DV : ML = ", nrow(df_pred_dv_ml), " vs Fusion = ", nrow(df_merged_dv))
}
log_msg("Appariement strict verifie : DV = ", nrow(df_merged_dv), " paires | IPRED203 = ", nrow(df_merged_ip), " paires.")

# ============================================================
# 4. METRIQUES, TESTS BOOTSTRAP APPARIES PATIENT (2 000 REP.) ET CLASSIFICATION
# ============================================================
calc_metrics_boot <- function(pred, ref, id_v, lbl, B = 2000L) {
  ok <- is.finite(pred) & is.finite(ref) & pred > 0 & ref > 0
  p <- pred[ok]; r <- ref[ok]; ids <- id_v[ok]
  pe <- (p - r) / r
  by_id <- split(seq_along(p), ids); np <- length(by_id)
  set.seed(2026)
  br <- numeric(B); bo <- numeric(B)
  for (b in seq_len(B)) {
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    br[b] <- 100 * sqrt(mean(pe[ix]^2))
    bo[b] <- 100 * mean(abs(pe[ix]) > 0.20)
  }
  bind_cols(lbl, tibble(
    n_occ      = length(p),
    n_pat      = np,
    n_fail     = sum(!ok),
    rho        = round(cor(p, r, method = "spearman"), 3),
    rMPE_pct   = round(100 * mean(pe), 2),
    rMSE_sq    = round(mean(pe^2), 5),
    rRMSE_pct  = round(100 * sqrt(mean(pe^2)), 2),
    rRMSE_IC95 = sprintf("%.2f [%.2f ; %.2f]", 100 * sqrt(mean(pe^2)), quantile(br, 0.025), quantile(br, 0.975)),
    MdAPE_pct  = round(100 * median(abs(pe)), 2),
    out20_pct  = round(100 * mean(abs(pe) > 0.20), 1),
    out20_IC95 = sprintf("%.1f [%.1f ; %.1f]", 100 * mean(abs(pe) > 0.20), quantile(bo, 0.025), quantile(bo, 0.975))
  ))
}

boot_paired_diff <- function(p_ml, p_refm, auc_ref, id_v, lbl, B = 2000L) {
  ok <- is.finite(p_ml) & is.finite(p_refm) & is.finite(auc_ref) & p_ml > 0 & p_refm > 0 & auc_ref > 0
  pe1 <- (p_ml[ok] - auc_ref[ok]) / auc_ref[ok]
  pe2 <- (p_refm[ok] - auc_ref[ok]) / auc_ref[ok]
  ids <- id_v[ok]
  by_id <- split(seq_along(pe1), ids); np <- length(by_id)
  set.seed(2026)
  dr <- numeric(B); do20 <- numeric(B)
  for (b in seq_len(B)) {
    ix <- unlist(by_id[sample.int(np, np, replace = TRUE)], use.names = FALSE)
    dr[b]   <- 100 * (sqrt(mean(pe1[ix]^2)) - sqrt(mean(pe2[ix]^2)))
    do20[b] <- 100 * (mean(abs(pe1[ix]) > 0.20) - mean(abs(pe2[ix]) > 0.20))
  }
  d_r <- 100 * (sqrt(mean(pe1^2)) - sqrt(mean(pe2^2)))
  d_o <- 100 * (mean(abs(pe1) > 0.20) - mean(abs(pe2) > 0.20))
  ci_r <- quantile(dr, c(0.025, 0.975))
  ci_o <- quantile(do20, c(0.025, 0.975))
  sig_r <- if (ci_r[2] < 0) "ML_meilleur" else if (ci_r[1] > 0) "Comp_meilleur" else "NS"
  sig_o <- if (ci_o[2] < 0) "ML_meilleur" else if (ci_o[1] > 0) "Comp_meilleur" else "NS"

  bind_cols(lbl, tibble(
    n_occ           = length(pe1),
    n_pat           = np,
    Diff_rRMSE_IC95 = sprintf("%.2f [%.2f ; %.2f]", d_r, ci_r[1], ci_r[2]),
    Sig_rRMSE       = sig_r,
    Diff_out20_IC95 = sprintf("%.1f [%.1f ; %.1f]", d_o, ci_o[1], ci_o[2]),
    Sig_out20       = sig_o
  ))
}

calc_cls_summary <- function(pred, ref, lbl) {
  ok <- is.finite(pred) & is.finite(ref) & pred > 0 & ref > 0
  p <- pred[ok]; r <- ref[ok]
  cls <- function(x) factor(ifelse(x < 30, "<30", ifelse(x <= 60, "30-60", ">60")), levels = c("<30", "30-60", ">60"))
  M <- as.matrix(table(Pred = cls(p), Ref = cls(r)))
  N <- sum(M); Po <- M / N; Pe <- outer(rowSums(Po), colSums(Po))
  W <- matrix(c(1, 0.5, 0, 0.5, 1, 0.5, 0, 0.5, 1), 3, 3)
  kw <- (sum(W * Po) - sum(W * Pe)) / (1 - sum(W * Pe))
  acc3 <- 100 * sum(diag(M)) / N
  maj  <- 100 * (M[1, 3] + M[3, 1]) / N

  r_3060 <- (r >= 30 & r <= 60); p_3060 <- (p >= 30 & p <= 60)
  acc_bin <- 100 * mean(r_3060 == p_3060)

  tp_u <- sum(p < 30 & r < 30); fn_u <- sum(p >= 30 & r < 30); tn_u <- sum(p >= 30 & r >= 30)
  sens_u30 <- if ((tp_u + fn_u) > 0) 100 * tp_u / (tp_u + fn_u) else NA_real_
  npv_u30  <- if ((tn_u + fn_u) > 0) 100 * tn_u / (tn_u + fn_u) else NA_real_

  bind_cols(lbl, tibble(
    n_occ = N, Acc3_pct = round(acc3, 1), Weighted_Kappa = round(kw, 3), Err_Maj_pct = round(maj, 1),
    Acc_Bin3060_pct = round(acc_bin, 1), Sens_lt30_pct = round(sens_u30, 1), NPV_lt30_pct = round(npv_u30, 1)
  ))
}

methods_cols <- c(
  "1_ML_SVM_Noisy10"   = "Pred_SVM_Noisy10",
  "2_ML_SVM_Noiseless" = "Pred_SVM_Noiseless",
  "3_ML_Reg_XGBoost"   = "Pred_XGB_Noisy10",
  "4_FullBayes_S12"    = "Pred_FB_S12",
  "5_MAP_BE_S12"       = "Pred_MAP_S12",
  "6_MAP_BE_Winter"    = "Pred_MAP_Winter",
  "7_MAP_BE_Chen"      = "Pred_MAP_Chen",
  "8_MAP_BE_Fromage"   = "Pred_MAP_Fromage"
)

log_msg("Calcul des tableaux comparatifs et tests bootstrap appariés (2 000 repetitions patient)...")

# Tableau 1 : Master comparatif Vraies DV (15 LSS x 8 methodes)
tab1_master_dv <- map_dfr(lss_15_vec, function(lc) {
  sub <- df_merged_dv %>% dplyr::filter(LSS == lc)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS", "Note")]
  map_dfr(names(methods_cols), function(mn) {
    calc_metrics_boot(sub[[methods_cols[[mn]]]], sub$AUC_logdown, sub$ID, mutate(meta, Methode = mn))
  })
}) %>% arrange(desc(n_pts), Rang_CV10, Methode)

# Tableau 2 : Differences appariees bootstrap patient (ML SVM-RBF Noisy10 minus chaque Bayesien)
comp_bayes <- c("4_FullBayes_S12", "5_MAP_BE_S12", "6_MAP_BE_Winter", "7_MAP_BE_Chen", "8_MAP_BE_Fromage")
tab2_paired_dv <- map_dfr(lss_15_vec, function(lc) {
  sub <- df_merged_dv %>% dplyr::filter(LSS == lc)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS")]
  map_dfr(comp_bayes, function(cb) {
    boot_paired_diff(
      sub$Pred_SVM_Noisy10, sub[[methods_cols[[cb]]]], sub$AUC_logdown, sub$ID,
      mutate(meta, Comparaison = paste0("ML_SVM_Noisy10 minus ", cb))
    )
  })
}) %>% arrange(desc(n_pts), Rang_CV10, Comparaison)

# Tableau 3 : Master comparatif 203 IPRED S12 (15 LSS x 8 methodes)
tab3_master_ip <- map_dfr(lss_15_vec, function(lc) {
  sub <- df_merged_ip %>% dplyr::filter(LSS == lc)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS", "Note")]
  map_dfr(names(methods_cols), function(mn) {
    calc_metrics_boot(sub[[methods_cols[[mn]]]], sub$AUC_logdown, sub$ID, mutate(meta, Methode = mn))
  })
}) %>% arrange(desc(n_pts), Rang_CV10, Methode)

# Tableau 4 : Classification clinique 30-60 mg.h/L (6 methodes principales sur vraies DV)
main6_cols <- methods_cols[c("1_ML_SVM_Noisy10", "4_FullBayes_S12", "5_MAP_BE_S12",
                             "6_MAP_BE_Winter", "7_MAP_BE_Chen", "8_MAP_BE_Fromage")]
tab4_cls_dv <- map_dfr(lss_15_vec, function(lc) {
  sub <- df_merged_dv %>% dplyr::filter(LSS == lc)
  meta <- sub[1, c("n_pts", "Rang_CV10", "LSS")]
  map_dfr(names(main6_cols), function(mn) {
    calc_cls_summary(sub[[main6_cols[[mn]]]], sub$AUC_logdown, mutate(meta, Methode = mn))
  })
}) %>% arrange(desc(n_pts), Rang_CV10, Methode)

# Tableau 5 : Benchmarks historiques Bayesiens S12 (0-2-4-6-8h et 0-2-4-6h sur vraies DV)
tab5_bench <- map_dfr(c("0-2-4-6-8h", "0-2-4-6h"), function(lc) {
  sub <- df_bayes_dv_all %>% dplyr::filter(LSS == lc)
  n_p <- length(parse_lss_times(lc))
  bind_rows(
    calc_metrics_boot(sub$Pred_FB_S12,  sub$AUC_logdown, sub$ID, tibble(LSS = lc, n_pts = n_p, Methode = "FullBayes_S12_Ref")),
    calc_metrics_boot(sub$Pred_MAP_S12, sub$AUC_logdown, sub$ID, tibble(LSS = lc, n_pts = n_p, Methode = "MAP_BE_S12_Ref"))
  )
})

# Sauvegardes CSV et RDS
write_csv(tab1_master_dv, file.path(dossier_s4b, "S4B_Table1_Master_Comparison_RealDV_All6Methods.csv"))
write_csv(tab2_paired_dv, file.path(dossier_s4b, "S4B_Table2_Paired_Bootstrap_ML_vs_Bayes_RealDV.csv"))
write_csv(tab3_master_ip, file.path(dossier_s4b, "S4B_Table3_Master_Comparison_IPRED203_All6Methods.csv"))
write_csv(tab4_cls_dv,    file.path(dossier_s4b, "S4B_Table4_Classification_30_60_ML_vs_Bayes_RealDV.csv"))
write_csv(tab5_bench,     file.path(dossier_s4b, "S4B_Table5_Benchmark_Ref_5pts_and_0246h.csv"))

saveRDS_safe(list(
  df_merged_dv    = df_merged_dv,
  df_merged_ip    = df_merged_ip,
  df_bayes_dv_all = df_bayes_dv_all
), file.path(dossier_s4b, "S4B_all_individual_predictions_DV_and_IPRED.rds"))

# ============================================================
# 5. FIGURES FINALES QUALITE PUBLICATION (ggplot2, fond blanc pur)
# ============================================================
log_msg("Generation des 4 figures finales ggplot2 (PNG 300 dpi + PDF)...")

pal_6 <- c(
  "ML SVM-RBF"    = "#08519C",
  "FullBayes S12" = "#238B45",
  "MAP-BE S12"    = "#74C476",
  "MAP-BE Winter" = "#D95F02",
  "MAP-BE Chen"   = "#7570B3",
  "MAP-BE Fromage"= "#E7298A"
)

map_meth_lbl <- c(
  "1_ML_SVM_Noisy10" = "ML SVM-RBF",
  "4_FullBayes_S12"  = "FullBayes S12",
  "5_MAP_BE_S12"     = "MAP-BE S12",
  "6_MAP_BE_Winter"  = "MAP-BE Winter",
  "7_MAP_BE_Chen"    = "MAP-BE Chen",
  "8_MAP_BE_Fromage" = "MAP-BE Fromage"
)

# --- Figure 1 : Comparaison rRMSE (%) des 6 methodes sur les 15 LSS (vraies DV) ---
df_f1 <- tab1_master_dv %>%
  dplyr::filter(Methode %in% names(map_meth_lbl)) %>%
  mutate(
    Meth_lbl = factor(unname(map_meth_lbl[Methode]), levels = names(pal_6)),
    Size_lbl = factor(paste0(n_pts, " concentrations"), levels = c("4 concentrations", "3 concentrations", "2 concentrations")),
    LSS_f    = factor(LSS, levels = rev(lss_15_vec)),
    rRMSE_cap = pmin(rRMSE_pct, 55)
  )

p_f1 <- ggplot(df_f1, aes(x = LSS_f, y = rRMSE_cap, color = Meth_lbl, shape = Meth_lbl)) +
  geom_hline(yintercept = 20, linetype = "dashed", color = "#CB181D", linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.65), size = 2.6) +
  coord_flip() +
  facet_wrap(~ Size_lbl, scales = "free_y", ncol = 1) +
  scale_color_manual(values = pal_6) +
  labs(
    title = "External Real-Patient Validation (Observed DV): ML SVM-RBF vs Bayesian Estimators",
    subtitle = "Relative RMSE (%) across the 15 frozen LSS (capped at 55% for display; see Table 1 for exact values)",
    x = NULL, y = "Relative RMSE (%)", color = NULL, shape = NULL
  ) +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

ggsave(file.path(dossier_s4b, "Fig_S4B_1_ML_vs_Bayes_15LSS_RealDV.png"), p_f1, width = 10, height = 9.5, dpi = 300)
ggsave(file.path(dossier_s4b, "Fig_S4B_1_ML_vs_Bayes_15LSS_RealDV.pdf"), p_f1, width = 10, height = 9.5)

# Identification automatique de la meilleure LSS externe par taille (selon ML SVM-RBF) + 0-2-4-8h
best_by_size <- tab1_master_dv %>%
  dplyr::filter(Methode == "1_ML_SVM_Noisy10") %>%
  group_by(n_pts) %>%
  arrange(rRMSE_pct) %>%
  dplyr::slice(1) %>%
  ungroup() %>%
  arrange(desc(n_pts))

lss_focus3 <- best_by_size$LSS

# --- Figure 2 : AUC predite vs AUC de reference (meilleure LSS par taille : ML vs FB S12 vs MAP S12) ---
df_f2 <- df_merged_dv %>%
  dplyr::filter(LSS %in% lss_focus3) %>%
  dplyr::select(n_pts, LSS, AUC_logdown, Pred_SVM_Noisy10, Pred_FB_S12, Pred_MAP_S12) %>%
  pivot_longer(cols = c(Pred_SVM_Noisy10, Pred_FB_S12, Pred_MAP_S12),
               names_to = "M_raw", values_to = "AUC_pred") %>%
  mutate(
    Methode = factor(case_when(
      M_raw == "Pred_SVM_Noisy10" ~ "ML SVM-RBF",
      M_raw == "Pred_FB_S12"      ~ "FullBayes S12",
      TRUE                        ~ "MAP-BE S12"
    ), levels = c("ML SVM-RBF", "FullBayes S12", "MAP-BE S12")),
    LSS_lbl = factor(paste0(n_pts, " pts: ", LSS), levels = paste0(best_by_size$n_pts, " pts: ", best_by_size$LSS))
  )

p_f2 <- ggplot(df_f2, aes(x = AUC_logdown, y = AUC_pred)) +
  geom_abline(slope = 1, intercept = 0, color = "black", linewidth = 0.6) +
  geom_abline(slope = 1.2, intercept = 0, linetype = "dotted", color = "grey45") +
  geom_abline(slope = 0.8, intercept = 0, linetype = "dotted", color = "grey45") +
  geom_point(aes(color = Methode), alpha = 0.6, size = 1.6) +
  facet_grid(LSS_lbl ~ Methode) +
  scale_color_manual(values = pal_6[c("ML SVM-RBF", "FullBayes S12", "MAP-BE S12")]) +
  coord_cartesian(xlim = c(0, 140), ylim = c(0, 140)) +
  labs(
    title = "Observed Reference vs Predicted MPA AUC 0-12h (External Real Patients, Observed DV)",
    subtitle = "Best external ML LSS per size | Solid line: identity; dotted lines: +/- 20% clinical bounds",
    x = "Reference MPA AUC 0-12h (mg.h/L)", y = "Predicted MPA AUC 0-12h (mg.h/L)"
  ) +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "none")

ggsave(file.path(dossier_s4b, "Fig_S4B_2_Obs_vs_Pred_TopLSS.png"), p_f2, width = 10, height = 8.5, dpi = 300)
ggsave(file.path(dossier_s4b, "Fig_S4B_2_Obs_vs_Pred_TopLSS.pdf"), p_f2, width = 10, height = 8.5)

# --- Figure 3 : Bland-Altman relatif (ML SVM-RBF vs FullBayes S12 sur 0-2-4-8h, 1-2-4-8h et meilleur 3 pts) ---
lss_ba <- unique(c("0-2-4-8h", "1-2-4-8h", best_by_size$LSS[best_by_size$n_pts == 3]))
df_f3 <- df_merged_dv %>%
  dplyr::filter(LSS %in% lss_ba) %>%
  dplyr::select(LSS, ID, OCC, AUC_logdown, Pred_SVM_Noisy10, Pred_FB_S12) %>%
  pivot_longer(cols = c(Pred_SVM_Noisy10, Pred_FB_S12), names_to = "M_raw", values_to = "AUC_pred") %>%
  mutate(
    Methode  = factor(ifelse(M_raw == "Pred_SVM_Noisy10", "ML SVM-RBF", "FullBayes S12"),
                      levels = c("ML SVM-RBF", "FullBayes S12")),
    mean_auc = 0.5 * (AUC_pred + AUC_logdown),
    rel_diff = 100 * (AUC_pred - AUC_logdown) / AUC_logdown,
    LSS      = factor(LSS, levels = lss_ba)
  )

ba_lbl <- df_f3 %>%
  group_by(LSS, Methode) %>%
  summarise(
    bias = mean(rel_diff), lo = bias - 1.96 * sd(rel_diff), hi = bias + 1.96 * sd(rel_diff),
    txt  = sprintf("Bias: %.1f%% | LoA: [%.1f%%, %.1f%%]", bias, lo, hi),
    .groups = "drop"
  )

p_f3 <- ggplot(df_f3, aes(x = mean_auc, y = rel_diff)) +
  geom_hline(yintercept = c(-20, 20), linetype = "dotted", color = "grey50", linewidth = 0.6) +
  geom_hline(data = ba_lbl, aes(yintercept = bias), color = "#08519C", linewidth = 0.75) +
  geom_hline(data = ba_lbl, aes(yintercept = lo),   color = "#CB181D", linetype = "dashed", linewidth = 0.65) +
  geom_hline(data = ba_lbl, aes(yintercept = hi),   color = "#CB181D", linetype = "dashed", linewidth = 0.65) +
  geom_point(alpha = 0.55, size = 1.5, color = "#252525") +
  geom_text(data = ba_lbl, aes(x = Inf, y = Inf, label = txt), hjust = 1.05, vjust = 1.4, size = 2.9) +
  facet_grid(LSS ~ Methode) +
  coord_cartesian(ylim = c(-75, 75)) +
  labs(
    title = "External Validation Relative Bland-Altman Plots: ML SVM-RBF vs Full Bayesian S12",
    subtitle = "Observed DV cohort | Dotted lines: +/- 20% clinical acceptability threshold",
    x = "Mean of Predicted and Reference AUC 0-12h (mg.h/L)",
    y = "Relative prediction error (%)"
  ) +
  theme_bw(base_size = 10.5)

ggsave(file.path(dossier_s4b, "Fig_S4B_3_Bland_Altman_ML_vs_FB.png"), p_f3, width = 9.5, height = 8.5, dpi = 300)
ggsave(file.path(dossier_s4b, "Fig_S4B_3_Bland_Altman_ML_vs_FB.pdf"), p_f3, width = 9.5, height = 8.5)

# --- Figure 4 : Distribution des erreurs relatives des 6 methodes sur la meilleure LSS par taille ---
df_f4 <- df_merged_dv %>%
  dplyr::filter(LSS %in% lss_focus3) %>%
  dplyr::select(n_pts, LSS, AUC_logdown, all_of(unname(main6_cols))) %>%
  pivot_longer(cols = all_of(unname(main6_cols)), names_to = "col_m", values_to = "AUC_pred") %>%
  mutate(
    pe_pct   = 100 * (AUC_pred - AUC_logdown) / AUC_logdown,
    Meth_lbl = factor(case_when(
      col_m == "Pred_SVM_Noisy10" ~ "ML SVM-RBF",
      col_m == "Pred_FB_S12"      ~ "FullBayes S12",
      col_m == "Pred_MAP_S12"     ~ "MAP-BE S12",
      col_m == "Pred_MAP_Winter"  ~ "MAP-BE Winter",
      col_m == "Pred_MAP_Chen"    ~ "MAP-BE Chen",
      TRUE                        ~ "MAP-BE Fromage"
    ), levels = names(pal_6)),
    LSS_lbl = factor(paste0(n_pts, " pts: ", LSS), levels = paste0(best_by_size$n_pts, " pts: ", best_by_size$LSS))
  ) %>%
  dplyr::filter(is.finite(pe_pct))

p_f4 <- ggplot(df_f4, aes(x = Meth_lbl, y = pe_pct, fill = Meth_lbl)) +
  geom_hline(yintercept = c(-20, 20), linetype = "dashed", color = "#CB181D", linewidth = 0.55) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  geom_boxplot(width = 0.55, outlier.alpha = 0.45, outlier.size = 1.3, alpha = 0.85) +
  facet_wrap(~ LSS_lbl, ncol = 1) +
  scale_fill_manual(values = pal_6) +
  coord_cartesian(ylim = c(-75, 75)) +
  labs(
    title = "Distribution of Individual Relative Prediction Errors Across Six Estimation Methods",
    subtitle = "External validation cohort (observed DV) on best ML LSS per size | Dashed lines: +/- 20%",
    x = NULL, y = "Relative prediction error (%)"
  ) +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1))

ggsave(file.path(dossier_s4b, "Fig_S4B_4_Error_Distributions_6Methods.png"), p_f4, width = 9.5, height = 8.5, dpi = 300)
ggsave(file.path(dossier_s4b, "Fig_S4B_4_Error_Distributions_6Methods.pdf"), p_f4, width = 9.5, height = 8.5)

log_msg("Etape 4B terminee avec succes. Fichiers sauvegardes dans : ", dossier_s4b)
writeLines_safe(log_lines, f_log)

# ============================================================
# 6. AFFICHAGE CONSOLE DES TABLEAUX CLES POUR ROUND 7
# ============================================================
afficher_bloc(tab1_master_dv %>% dplyr::filter(Methode %in% c("1_ML_SVM_Noisy10", "4_FullBayes_S12", "5_MAP_BE_S12",
                                                              "6_MAP_BE_Winter", "7_MAP_BE_Chen", "8_MAP_BE_Fromage")) %>%
                dplyr::select(n_pts, Rang_CV10, LSS, Methode, n_occ, rMPE_pct, rRMSE_IC95, MdAPE_pct, out20_IC95),
              "1. MASTER COMPARATIF EXTERNE (VRAIES DV) : 6 METHODES SUR LES 15 LSS FIGEES")
afficher_bloc(tab2_paired_dv %>% dplyr::filter(grepl("FullBayes_S12|MAP_BE_S12", Comparaison)),
              "2A. BOOTSTRAP APPARIE PATIENT (VRAIES DV) : ML SVM-RBF VS FULL BAYES S12 ET MAP-BE S12")
afficher_bloc(tab2_paired_dv %>% dplyr::filter(grepl("Winter|Chen|Fromage", Comparaison)),
              "2B. BOOTSTRAP APPARIE PATIENT (VRAIES DV) : ML SVM-RBF VS MAP-BE WINTER, CHEN & FROMAGE")
afficher_bloc(tab3_master_ip %>% dplyr::filter(Methode %in% c("1_ML_SVM_Noisy10", "4_FullBayes_S12", "5_MAP_BE_S12",
                                                              "6_MAP_BE_Winter", "7_MAP_BE_Chen", "8_MAP_BE_Fromage")) %>%
                dplyr::select(n_pts, Rang_CV10, LSS, Methode, n_occ, rMPE_pct, rRMSE_pct, MdAPE_pct, out20_pct),
              "3. MASTER COMPARATIF EXTERNE SUR 203 IPRED S12 (DENOMINATEUR COMMUN)")
afficher_bloc(tab4_cls_dv,
              "4. CLASSIFICATION CLINIQUE 30-60 MG.H/L (VRAIES DV) : ML SVM-RBF VS BAYESIENS")
afficher_bloc(tab5_bench,
              "5. BENCHMARKS DE REFERENCE S12 (0-2-4-6-8H ET 0-2-4-6H SUR VRAIES DV)")
})
  }), finally = stop_log(log_con))
}
