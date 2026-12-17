# =============================================================================
# 07_dev_ml_simulation_selection - ML development: simulations, algorithm choice, LSS freezing
# -----------------------------------------------------------------------------
# Steps 1-3 of the pure-ML workflow (Sayadi et al.), on simulated profiles only:
# 6,000 virtual patients from 4 PopPK models, comparison of 5 algorithms, permutation
# importance of sampling times and freezing of 15 LSS + hyperparameters.
# The held-out patients are never loaded.
# Source: ML_MYFO_NOV_26.Rmd, chunks "ETAPE 1", "ETAPE 2", "ETAPE 3"
# This is a verbatim port of the original notebook chunk. Only input/output
# paths were adapted (lines marked "[ported: ...]"); outputs are written to the
# run folder. The code runs inside local() so that its helper functions cannot
# mask the shared library used by the main evaluation scripts.
# =============================================================================
source("analysis/00_setup.R")
if (!isTRUE(RUN_DEV_ML)) {
  message("RUN_DEV_ML = FALSE in config/config.R: 07_dev_ml_simulation_selection skipped.")
} else {
  for (p in c("mrgsolve", "tidymodels", "doParallel", "ranger", "earth")) if (!requireNamespace(p, quietly = TRUE)) stop("Package required: ", p)
  log_con <- start_log("07_dev_ml_simulation_selection")
  tryCatch(local({
# ---- Step 1: multi-model simulation pool (development engine with approximate tail) ----
local({
library(tidyverse)
library(mrgsolve)
library(parallel)

# ============================================================
# ETAPE 1 : SIMULATION MULTI-MODELES (4 MODELES PopPK x 1 500 PROFILS)
# GARDE-FOU : BASE TEST EXTERNE STRICTEMENT NON CHARGEE
# ============================================================
set.seed(2026)

dossier_etape4 <- DIR_WORK   # [ported: path adapted]
dossier_ml     <- file.path(DIR_DEV, "ml")   # [ported: path adapted]
dossier_s1     <- file.path(dossier_ml, "step1_simulations")
if (!dir.exists(dossier_s1)) dir.create(dossier_s1, recursive = TRUE)

f_s12_pop  <- F_S12_POP   # [ported: path adapted]
f_train_v4 <- F_TRAIN_V4   # [ported: path adapted]

if (!file.exists(f_s12_pop))  stop("Parametres S12 introuvables : ", f_s12_pop)
if (!file.exists(f_train_v4)) stop("Base d'entrainement v4 introuvable : ", f_train_v4)

n_per_model <- 1500L
t_grid <- c(0, 0.3, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
t_fine <- sort(unique(round(c(seq(0, 12, by = 0.05), 0.3), 4)))

# Distribution realiste harmonisee des doses EC-MPS (alignee sur Table 1 : med 360, IQR 360-720)
doses_vals <- c(180, 360, 540, 720, 1080)
doses_prob <- c(0.12, 0.39, 0.19, 0.25, 0.05)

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

calc_auc_logdown <- function(t_v, c_v) {
  dt <- diff(t_v)
  c1 <- c_v[-length(c_v)]
  c2 <- c_v[-1]
  slin <- 0.5 * dt * (c1 + c2)
  sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
  sum(sld)
}

afficher_bloc <- function(df, titre) {
  options(width = 250)
  cat("\n============================================================\n")
  cat(titre, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}

# ============================================================
# 1. CHARGEMENT DE LA COHORTE D'ENTRAINEMENT REELLE (n = 806)
#    (Sert uniquement aux distributions empiriques de S12 et au graphe QC)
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

occ_tr_r <- obs_tr %>%
  group_by(ID, OCC) %>%
  summarise(n_pts = n(), t_last = max(TIME), .groups = "drop") %>%
  filter(n_pts >= 6, t_last >= 6)

calc_nca_real <- function(t_v, c_v, ii = 12) {
  o <- order(t_v); t_v <- t_v[o]; c_v <- c_v[o]
  has_c0 <- any(abs(t_v) <= 1e-4); t_last <- max(t_v)
  c0_v   <- if (has_c0) c_v[1] else c_v[length(c_v)]
  tc <- t_v; cc <- c_v
  if (!has_c0) { tc <- c(0, tc); cc <- c(c0_v, cc) }
  if (t_last < ii - 1e-4) { tc <- c(tc, ii); cc <- c(cc, c0_v) }
  calc_auc_logdown(tc, cc)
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

train_real_806 <- obs_tr %>%
  semi_join(occ_tr_r, by = c("ID", "OCC")) %>%
  group_by(ID, OCC) %>%
  summarise(AUC_ref = calc_nca_real(TIME, DV_eff, ii = 12), .groups = "drop") %>%
  left_join(meta_tr, by = c("ID", "OCC")) %>%
  filter(!is.na(AMT_dose), AUC_ref > 0)

cat(sprintf("Cohorte train reelle (reference graphique uniquement) : n = %d occasions\n", nrow(train_real_806)))

# ============================================================
# 2. MODELE 1 : de WINTER ET AL. (2008) - mrgsolve (n = 1 500)
# ============================================================
message("\n[1/4] Simulation Modele 1 : de Winter et al. (2008)...")
code_winter <- "
$PARAM
TVCL = 16, TVVC = 40, TVVP = 518, TVQ = 22, TVKA = 3,
TVALAG1 = 0.95, TVALAG2 = 1.88, TVALAG3 = 4.83,
POP_MIX = 1

$CMT GUT CENT PERI

$OMEGA
0.1521
0.693
0.475
3.219
1.5
0.16

$MAIN
double CL = TVCL * exp(ETA(1));
double VC = TVVC * exp(ETA(2));
double Q  = TVQ  * exp(ETA(3));
double VP = TVVP * exp(ETA(4));
double KA = TVKA * exp(ETA(5));

double ALAG_BASE = TVALAG1;
if (POP_MIX == 2) ALAG_BASE = TVALAG2;
if (POP_MIX == 3) ALAG_BASE = TVALAG3;

double ALAG_RAW = ALAG_BASE * exp(ETA(6));
int BAD_ALAG = 0;
if (ALAG_RAW >= 11.8) {
  BAD_ALAG = 1;
  ALAG_GUT = 11.8;
} else {
  ALAG_GUT = ALAG_RAW;
}

$ODE
dxdt_GUT  = -KA * GUT;
dxdt_CENT = KA * GUT - (CL / VC) * CENT - Q * (CENT / VC - PERI / VP);
dxdt_PERI = Q * (CENT / VC - PERI / VP);

$TABLE
double CP = CENT / VC;

$CAPTURE CP CL ALAG_RAW BAD_ALAG
"
mod_winter <- mcode("myfo_winter_s1", code_winter, quiet = TRUE)

set.seed(20261)
ev_winter <- tibble(
  ID      = seq_len(n_per_model),
  time    = 0,
  cmt     = 1,
  evid    = 1,
  ii      = 12,
  ss      = 1,
  amt     = sample(doses_vals, n_per_model, replace = TRUE, prob = doses_prob),
  POP_MIX = sample(c(1L, 2L, 3L), n_per_model, replace = TRUE, prob = c(0.51, 0.32, 0.17))
)

sim_w_raw <- mod_winter %>%
  data_set(ev_winter) %>%
  mrgsim(end = -1, add = t_fine, obsonly = TRUE, maxsteps = 50000, rtol = 1e-6, atol = 1e-8) %>%
  as_tibble() %>%
  mutate(time_r = round(time, 4))

w_auc <- sim_w_raw %>%
  group_by(ID) %>%
  summarise(
    CL          = first(CL),
    BAD_ALAG    = max(BAD_ALAG),
    any_bad_cp  = any(!is.finite(CP) | CP < 0),
    AUC_fine    = if (!any(!is.finite(CP) | CP < 0)) calc_auc_logdown(time_r, CP) else NA_real_,
    C0_chk      = CP[which.min(abs(time_r - 0))],
    C12_chk     = CP[which.min(abs(time_r - 12))],
    .groups     = "drop"
  ) %>%
  left_join(select(ev_winter, ID, AMT = amt), by = "ID") %>%
  mutate(
    AUC_exact   = AMT / CL,
    rel_err_ss  = abs(AUC_fine - AUC_exact) / pmax(AUC_exact, 1e-6),
    qc_fail_num = BAD_ALAG == 1 | any_bad_cp | !is.finite(AUC_fine) | AUC_fine <= 0 | rel_err_ss > 0.05
  )

w_wide <- sim_w_raw %>%
  filter(time_r %in% round(t_grid, 4)) %>%
  mutate(t_col = paste0("C", time_r)) %>%
  select(ID, t_col, CP) %>%
  pivot_wider(names_from = t_col, values_from = CP) %>%
  left_join(w_auc, by = "ID") %>%
  mutate(source_model = "Winter_2008", AUC_ref = AUC_fine)

# ============================================================
# 3. MODELE 2 : CHEN ET AL. (2018) - Modeling Group Final Table 4 (n = 1 500)
#    CL/F = 9.7 * exp(0.33 * CICLO), Dose_MPA = 0.936 * AMT, CsA = 75.4%
# ============================================================
message("[2/4] Simulation Modele 2 : Chen et al. (2018, Modeling Group Final)...")
code_chen <- "
$PARAM
TVCL = 9.7, TVVC = 30.8, TVQ = 24.0, TVVP = 682,
TVKA = 0.80, TVALAG = 0.88, THETA_CNI = 0.33,
CICLO = 1

$CMT GUT CENT PERI

$OMEGA
0.17331 // ln(1 + 0.435^2)
0.62321 // ln(1 + 0.930^2)
0.35791 // ln(1 + 0.656^2)
1.25173 // ln(1 + 1.580^2)
0.42241 // ln(1 + 0.725^2)
0.04601 // ln(1 + 0.217^2)

$MAIN
double CL   = TVCL * exp(THETA_CNI * CICLO) * exp(ETA(1));
double VC   = TVVC * exp(ETA(2));
double Q    = TVQ  * exp(ETA(3));
double VP   = TVVP * exp(ETA(4));
double KA   = TVKA * exp(ETA(5));
double ALAG_RAW = TVALAG * exp(ETA(6));
int BAD_ALAG = 0;
if (ALAG_RAW >= 11.8) {
  BAD_ALAG = 1;
  ALAG_GUT = 11.8;
} else {
  ALAG_GUT = ALAG_RAW;
}

$ODE
dxdt_GUT  = -KA * GUT;
dxdt_CENT = KA * GUT - (CL / VC) * CENT - Q * (CENT / VC - PERI / VP);
dxdt_PERI = Q * (CENT / VC - PERI / VP);

$TABLE
double CP = CENT / VC;

$CAPTURE CP CL ALAG_RAW BAD_ALAG
"
mod_chen <- mcode("myfo_chen_s1", code_chen, quiet = TRUE)

set.seed(20262)
amt_chen_ecmps <- sample(doses_vals, n_per_model, replace = TRUE, prob = doses_prob)
ev_chen <- tibble(
  ID        = seq_len(n_per_model),
  time      = 0,
  cmt       = 1,
  evid      = 1,
  ii        = 12,
  ss        = 1,
  AMT_ECMPS = amt_chen_ecmps,
  amt       = 0.936 * amt_chen_ecmps,
  CICLO     = rbinom(n_per_model, 1, prob = 49 / 65)
)

sim_c_raw <- mod_chen %>%
  data_set(ev_chen) %>%
  mrgsim(end = -1, add = t_fine, obsonly = TRUE, maxsteps = 50000, rtol = 1e-6, atol = 1e-8) %>%
  as_tibble() %>%
  mutate(time_r = round(time, 4))

c_auc <- sim_c_raw %>%
  group_by(ID) %>%
  summarise(
    CL          = first(CL),
    BAD_ALAG    = max(BAD_ALAG),
    any_bad_cp  = any(!is.finite(CP) | CP < 0),
    AUC_fine    = if (!any(!is.finite(CP) | CP < 0)) calc_auc_logdown(time_r, CP) else NA_real_,
    C0_chk      = CP[which.min(abs(time_r - 0))],
    C12_chk     = CP[which.min(abs(time_r - 12))],
    .groups     = "drop"
  ) %>%
  left_join(select(ev_chen, ID, AMT = AMT_ECMPS, amt_mpa = amt), by = "ID") %>%
  mutate(
    AUC_exact   = amt_mpa / CL,
    rel_err_ss  = abs(AUC_fine - AUC_exact) / pmax(AUC_exact, 1e-6),
    qc_fail_num = BAD_ALAG == 1 | any_bad_cp | !is.finite(AUC_fine) | AUC_fine <= 0 | rel_err_ss > 0.05
  )

c_wide <- sim_c_raw %>%
  filter(time_r %in% round(t_grid, 4)) %>%
  mutate(t_col = paste0("C", time_r)) %>%
  select(ID, t_col, CP) %>%
  pivot_wider(names_from = t_col, values_from = CP) %>%
  left_join(c_auc, by = "ID") %>%
  mutate(source_model = "Chen_2018", AUC_ref = AUC_fine)

# ============================================================
# 4. MODELE 3 : FROMAGE ET AL. (2024) - Re-simulation analytique Table 2 (n = 1 500)
#    Proportions d'indications de l'article : Rein/Foie 77/112, Coeur/Poum/Moelle 23/112, MAI 12/112
# ============================================================
message("[3/4] Simulation Modele 3 : Fromage et al. (2024, analytique Table 2)...")
set.seed(20263)

ind_f <- sample(c("Rein_Foie", "Coeur_Poum_Moelle", "MAI"), n_per_model, replace = TRUE, prob = c(77, 23, 12) / 112)
beta_b2_f <- case_when(ind_f == "Coeur_Poum_Moelle" ~ 0.59, ind_f == "MAI" ~ -0.17, TRUE ~ 0.0)

par_f <- tibble(
  ID     = seq_len(n_per_model),
  AMT    = sample(doses_vals, n_per_model, replace = TRUE, prob = doses_prob),
  C0     = 2.21 * exp(rnorm(n_per_model, 0, 0.49)),
  a1     = 1280.97,
  b1     = 418.42 * exp(rnorm(n_per_model, 0, sqrt(0.92^2 + 1.08^2))),
  a2     = 395.34,
  b2     = 95.69 * exp(beta_b2_f + rnorm(n_per_model, 0, 0.52)),
  FAIV   = 7.87 * exp(rnorm(n_per_model, 0, 0.12)),
  alpha  = 1.81 * exp(rnorm(n_per_model, 0, 0.44)),
  r      = 0.79
)

cc_fromage_t <- function(tj, p_df) {
  if (tj <= 0) return(p_df$C0)
  d1 <- p_df$b1 - p_df$alpha
  d2 <- p_df$b2 - p_df$alpha
  ok1 <- d1 > 0.5
  ok2 <- d2 > 0.5
  phi1 <- rep(NA_real_, nrow(p_df))
  phi2 <- rep(NA_real_, nrow(p_df))
  if (any(ok1)) {
    phi1[ok1] <- exp(pgamma(d1[ok1] * tj, shape = p_df$a1[ok1], rate = 1, log.p = TRUE) +
                       p_df$a1[ok1] * log(p_df$b1[ok1] / d1[ok1]) - p_df$alpha[ok1] * tj)
  }
  if (any(ok2)) {
    phi2[ok2] <- exp(pgamma(d2[ok2] * tj, shape = p_df$a2[ok2], rate = 1, log.p = TRUE) +
                       p_df$a2[ok2] * log(p_df$b2[ok2] / d2[ok2]) - p_df$alpha[ok2] * tj)
  }
  p_df$C0 + (p_df$FAIV * p_df$AMT / 100) * (p_df$r * phi1 + (1 - p_df$r) * phi2)
}

C_f_fine <- matrix(NA_real_, nrow = n_per_model, ncol = length(t_fine))
for (j in seq_along(t_fine)) C_f_fine[, j] <- cc_fromage_t(t_fine[j], par_f)

auc_f_v <- apply(C_f_fine, 1, function(cv) {
  if (any(!is.finite(cv) | cv < 0)) NA_real_ else calc_auc_logdown(t_fine, cv)
})

idx_grid_in_fine <- match(round(t_grid, 4), round(t_fine, 4))
C_f_grid <- C_f_fine[, idx_grid_in_fine, drop = FALSE]
colnames(C_f_grid) <- paste0("C", round(t_grid, 4))

f_wide <- bind_cols(
  tibble(ID = par_f$ID, AMT = par_f$AMT, source_model = "Fromage_2024"),
  as_tibble(C_f_grid),
  tibble(
    AUC_fine    = auc_f_v,
    AUC_exact   = NA_real_,
    rel_err_ss  = NA_real_,
    AUC_ref     = auc_f_v,
    qc_fail_num = (par_f$b1 <= par_f$alpha + 0.5) | (par_f$b2 <= par_f$alpha + 0.5) |
                  !is.finite(auc_f_v) | auc_f_v <= 0 | apply(!is.finite(C_f_grid) | C_f_grid < 0, 1, any)
  )
)

# ============================================================
# 5. MODELE 4 : S12_omB060_monoErr - Analytique periodique (n = 1 500)
# ============================================================
message("[4/4] Simulation Modele 4 : S12_omB060_monoErr...")
dp <- lire_mlx(f_s12_pop)
pv <- setNames(num_safe(dp[[2]]), dp[[1]])
p8 <- c("CL_F", "beta", "d_alpha", "u_fa", "u_f1", "u_t1", "sh2", "db2")
pop8 <- setNames(vapply(paste0(p8, "_pop"), function(nm) pv[[nm]], numeric(1)), p8)
om8  <- setNames(vapply(paste0("omega_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
ga8  <- setNames(vapply(paste0("gamma_", p8), function(nm) if (nm %in% names(pv)) pv[[nm]] else 0, numeric(1)), p8)
sd_tot8 <- sqrt(om8^2 + ga8^2)
betas_cl <- pv[grep("^beta_CL_F_", names(pv))]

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

set.seed(20264)
# Tirage empirique conjoint des covariables depuis la cohorte d'entrainement (n = 806)
cov_s12 <- train_real_806[sample.int(nrow(train_real_806), n_per_model, replace = TRUE), ]
amt_s12 <- sample(doses_vals, n_per_model, replace = TRUE, prob = doses_prob)

lp_s12 <- matrix(rep(log(pop8), each = n_per_model), nrow = n_per_model)
for (k in seq_len(n_per_model)) {
  add <- 0
  if ("beta_CL_F_PG_early_clean" %in% names(betas_cl)) add <- add + betas_cl[["beta_CL_F_PG_early_clean"]] * cov_s12$PG_early_clean[k]
  for (nm in c(paste0("beta_CL_F_IND_clean_", cov_s12$IND_clean[k]),
               paste0("beta_CL_F_SEX_0_", cov_s12$SEX_0[k]),
               paste0("beta_CL_F_COT_ciclo_", cov_s12$COT_ciclo[k]))) {
    if (nm %in% names(betas_cl)) add <- add + betas_cl[[nm]]
  }
  lp_s12[k, 1] <- lp_s12[k, 1] + add
}
for (j in seq_along(p8)) {
  if (sd_tot8[j] > 0) lp_s12[, j] <- lp_s12[, j] + rnorm(n_per_model, 0, sd_tot8[j])
}
pm_s12 <- exp(lp_s12)

C_s_fine <- matrix(NA_real_, nrow = n_per_model, ncol = length(t_fine))
for (j in seq_along(t_fine)) C_s_fine[, j] <- cc_sup_mono_t(t_fine[j], pm_s12, amt_s12, db1_fix = 20, tau = 12)

auc_s_fine  <- apply(C_s_fine, 1, function(cv) if (any(!is.finite(cv) | cv < 0)) NA_real_ else calc_auc_logdown(t_fine, cv))
auc_s_exact <- amt_s12 / pm_s12[, 1]
rel_s_ss    <- abs(auc_s_fine - auc_s_exact) / pmax(auc_s_exact, 1e-6)

C_s_grid <- C_s_fine[, idx_grid_in_fine, drop = FALSE]
colnames(C_s_grid) <- paste0("C", round(t_grid, 4))

s_wide <- bind_cols(
  tibble(ID = seq_len(n_per_model), AMT = amt_s12, source_model = "S12_2026"),
  as_tibble(C_s_grid),
  tibble(
    AUC_fine    = auc_s_fine,
    AUC_exact   = auc_s_exact,
    rel_err_ss  = rel_s_ss,
    AUC_ref     = auc_s_fine,
    qc_fail_num = !is.finite(auc_s_fine) | auc_s_fine <= 0 | rel_s_ss > 0.05 |
                  apply(!is.finite(C_s_grid) | C_s_grid < 0, 1, any)
  )
)

# ============================================================
# 6. FUSION, CONTROLE QUALITE (1%-99% PAR MODELE) ET VERSION BRUITEE 10% + LOQ
# ============================================================
conc_cols <- paste0("C", round(t_grid, 4))
keep_cols <- c("source_model", "ID", "AMT", "AUC_ref", "AUC_exact", "rel_err_ss", "qc_fail_num", conc_cols)

sim_all_raw <- bind_rows(
  select(w_wide, all_of(keep_cols)),
  select(c_wide, all_of(keep_cols)),
  select(f_wide, all_of(keep_cols)),
  select(s_wide, all_of(keep_cols))
) %>%
  mutate(sim_id = paste0(source_model, "_", sprintf("%04d", ID)))

# Filtrage QC conservateur (echec numerique puis percentiles 1%-99% par modele source)
sim_qc <- sim_all_raw %>%
  group_by(source_model) %>%
  mutate(
    q01_auc    = quantile(AUC_ref[!qc_fail_num], probs = 0.01, na.rm = TRUE),
    q99_auc    = quantile(AUC_ref[!qc_fail_num], probs = 0.99, na.rm = TRUE),
    qc_outlier = !qc_fail_num & (AUC_ref < q01_auc | AUC_ref > q99_auc),
    qc_keep    = !qc_fail_num & !qc_outlier
  ) %>%
  ungroup()

tab_qc <- sim_qc %>%
  group_by(source_model) %>%
  summarise(
    n_nominal        = n(),
    n_fail_numerique = sum(qc_fail_num),
    n_outlier_1_99   = sum(qc_outlier),
    n_retained       = sum(qc_keep),
    pct_retained     = round(100 * mean(qc_keep), 1),
    max_err_SS_pct   = if (all(is.na(rel_err_ss[qc_keep]))) NA_real_ else round(100 * max(rel_err_ss[qc_keep], na.rm = TRUE), 3),
    q01_AUC          = round(first(q01_auc), 2),
    q99_AUC          = round(first(q99_auc), 2),
    .groups          = "drop"
  )

sim_clean_noiseless <- sim_qc %>%
  filter(qc_keep) %>%
  mutate(
    AUC_class_bin = factor(ifelse(AUC_ref >= 30 & AUC_ref <= 60, "In_target_30_60", "Out_of_target"),
                           levels = c("In_target_30_60", "Out_of_target")),
    AUC_class_3   = factor(ifelse(AUC_ref < 30, "<30", ifelse(AUC_ref <= 60, "30-60", ">60")),
                           levels = c("<30", "30-60", ">60"))
  ) %>%
  select(sim_id, source_model, AMT, AUC_ref, AUC_class_bin, AUC_class_3, all_of(conc_cols))

# Jeu de sensibilite : bruit analytique log-normal 10% CV + censure LOQ = 0.5 mg/L (imputee a 0.25)
set.seed(20265)
C_mat_clean <- as.matrix(sim_clean_noiseless[, conc_cols])
C_mat_noisy <- C_mat_clean * exp(matrix(rnorm(length(C_mat_clean), 0, 0.10), nrow = nrow(C_mat_clean)))
pct_blq_sim <- round(100 * mean(C_mat_noisy < 0.5), 2)
C_mat_noisy <- ifelse(C_mat_noisy < 0.5, 0.25, C_mat_noisy)
colnames(C_mat_noisy) <- conc_cols

sim_clean_noisy10 <- bind_cols(
  select(sim_clean_noiseless, sim_id, source_model, AMT, AUC_ref, AUC_class_bin, AUC_class_3),
  as_tibble(C_mat_noisy)
)

cat(sprintf("\nProfils retenus au total : n = %d / %d | Taux BLQ (<0.5 mg/L) dans jeu bruite 10%% : %.2f%%\n",
            nrow(sim_clean_noiseless), nrow(sim_all_raw), pct_blq_sim))

# Resume comparatif des distributions d'AUC (4 modeles simules vs base train reelle n = 806)
tab_auc_comp <- bind_rows(
  sim_clean_noiseless %>% select(Groupe = source_model, AUC_ref),
  sim_clean_noiseless %>% mutate(Groupe = "Pool_4_Modeles") %>% select(Groupe, AUC_ref),
  train_real_806      %>% mutate(Groupe = "Train_Reel_806") %>% select(Groupe, AUC_ref)
) %>%
  group_by(Groupe) %>%
  summarise(
    n            = n(),
    AUC_min      = round(min(AUC_ref), 1),
    AUC_Q1       = round(quantile(AUC_ref, 0.25), 1),
    AUC_median   = round(median(AUC_ref), 1),
    AUC_mean     = round(mean(AUC_ref), 1),
    AUC_Q3       = round(quantile(AUC_ref, 0.75), 1),
    AUC_max      = round(max(AUC_ref), 1),
    pct_lt30     = round(100 * mean(AUC_ref < 30), 1),
    pct_30_60    = round(100 * mean(AUC_ref >= 30 & AUC_ref <= 60), 1),
    pct_gt60     = round(100 * mean(AUC_ref > 60), 1),
    .groups      = "drop"
  )

# ============================================================
# 7. SAUVEGARDES ET FIGURES DIAGNOSTIQUES QUALITE PUBLICATION
# ============================================================
saveRDS_safe(sim_clean_noiseless, file.path(dossier_s1, "S1_sim_clean_noiseless.rds"))
saveRDS_safe(sim_clean_noisy10,   file.path(dossier_s1, "S1_sim_clean_noisy10_LOQ.rds"))
write_csv(sim_clean_noiseless, file.path(dossier_s1, "S1_sim_clean_noiseless.csv"))
write_csv(sim_clean_noisy10,   file.path(dossier_s1, "S1_sim_clean_noisy10_LOQ.csv"))
write_csv(tab_qc,              file.path(dossier_s1, "S1_QC_summary_by_model.csv"))
write_csv(tab_auc_comp,        file.path(dossier_s1, "S1_AUC_summary_by_model_vs_TrainReal.csv"))

# Figure S1 : Superposition des distributions d'AUC (4 modeles simules vs Train reel n = 806)
df_plot_auc <- bind_rows(
  sim_clean_noiseless %>% select(Groupe = source_model, AUC_ref),
  train_real_806      %>% mutate(Groupe = "Train_Reel_806") %>% select(Groupe, AUC_ref)
) %>%
  mutate(Groupe = factor(Groupe, levels = c("Train_Reel_806", "S12_2026", "Fromage_2024", "Chen_2018", "Winter_2008")))

p_auc <- ggplot(df_plot_auc, aes(x = AUC_ref, color = Groupe, linetype = Groupe)) +
  geom_vline(xintercept = c(30, 60), linetype = "dotted", color = "grey45", linewidth = 0.6) +
  geom_density(linewidth = 0.95) +
  coord_cartesian(xlim = c(0, 150)) +
  scale_color_manual(values = c("Train_Reel_806" = "black", "S12_2026" = "#08519C",
                                "Fromage_2024" = "#31A354", "Chen_2018" = "#E6550D", "Winter_2008" = "#756BB1")) +
  scale_linetype_manual(values = c("Train_Reel_806" = "solid", "S12_2026" = "solid",
                                   "Fromage_2024" = "dashed", "Chen_2018" = "dotdash", "Winter_2008" = "longdash")) +
  labs(
    title = "Distribution of Simulated Reference AUC 0-12h Across the Four PopPK Models",
    subtitle = "Comparison against the real training cohort (n = 806; external test cohort strictly excluded)",
    x = "Reference MPA AUC 0-12h (mg.h/L)",
    y = "Density",
    caption = "Dotted vertical lines: 30-60 mg.h/L therapeutic window. Simulated outliers outside 1st-99th percentiles excluded."
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.title = element_blank())

ggsave(file.path(dossier_s1, "Fig_S1_AUC_Distributions_4Models_vs_TrainReal.png"), p_auc, width = 9, height = 5.5, dpi = 300)
ggsave(file.path(dossier_s1, "Fig_S1_AUC_Distributions_4Models_vs_TrainReal.pdf"), p_auc, width = 9, height = 5.5)

# Figure S2 : Profils concentration-temps (5e, 50e, 95e percentiles + 40 profils individuels par modele)
set.seed(2026)
ids_sample <- sim_clean_noiseless %>% group_by(source_model) %>% slice_sample(n = 40) %>% pull(sim_id)
df_long_all <- sim_clean_noiseless %>%
  pivot_longer(cols = all_of(conc_cols), names_to = "t_str", values_to = "Conc") %>%
  mutate(TIME = as.numeric(sub("^C", "", t_str)))

df_perc <- df_long_all %>%
  group_by(source_model, TIME) %>%
  summarise(p05 = quantile(Conc, 0.05), p50 = median(Conc), p95 = quantile(Conc, 0.95), .groups = "drop")

df_spag <- df_long_all %>% filter(sim_id %in% ids_sample)

p_prof <- ggplot() +
  geom_line(data = df_spag, aes(x = TIME, y = Conc, group = sim_id), color = "grey70", alpha = 0.4, linewidth = 0.35) +
  geom_ribbon(data = df_perc, aes(x = TIME, ymin = p05, ymax = p95), fill = "#3182BD", alpha = 0.20) +
  geom_line(data = df_perc, aes(x = TIME, y = p50), color = "#08519C", linewidth = 1.0) +
  facet_wrap(~ source_model, ncol = 2, scales = "free_y") +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8, 10, 12)) +
  labs(
    title = "Simulated MPA Concentration-Time Profiles by Source PopPK Model (Noiseless)",
    subtitle = "Blue line: median; shaded band: 5th-95th percentiles; grey lines: 40 randomly sampled virtual profiles per model",
    x = "Time after dose (hours)",
    y = "Simulated MPA concentration (mg/L)"
  ) +
  theme_bw(base_size = 11)

ggsave(file.path(dossier_s1, "Fig_S2_PK_Profiles_4Models.png"), p_prof, width = 9.5, height = 6.5, dpi = 300)
ggsave(file.path(dossier_s1, "Fig_S2_PK_Profiles_4Models.pdf"), p_prof, width = 9.5, height = 6.5)

afficher_bloc(tab_qc,       "CONTROLE QUALITE DES SIMULATIONS PAR MODELE (1 500 NOMINAUX / MODELE)")
afficher_bloc(tab_auc_comp, "DISTRIBUTIONS D'AUC SIMULEES (4 MODELES) VS COHORTE TRAIN REELLE (n = 806)")
})

# ---- Step 2: comparison of five candidate algorithms (simulated data only) ----
local({
# ============================================================
# ETAPE 2 : COMPARAISON DES 5 ALGORITHMES ML CANDIDATS
# (XGBoost, Random Forest, SVM-RBF, MARS, glmnet LASSO)
# GARDE-FOU : BASE TEST REELLE EXTERNE STRICTEMENT NON CHARGEE
# ============================================================
req_pkgs <- c("tidyverse", "tidymodels", "doParallel", "xgboost", "ranger", "kernlab", "earth", "glmnet")
miss_pkgs <- req_pkgs[!vapply(req_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_pkgs) > 0) {
  stop("Packages manquants : ", paste(miss_pkgs, collapse = ", "),
       "\nInstallez-les via : install.packages(c(",
       paste0("\"", miss_pkgs, "\"", collapse = ", "), "))")
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(tidymodels)
  library(doParallel)
})

tidymodels_prefer()
set.seed(2026)

# ============================================================
# 0. CONFIGURATION ET CHEMINS
# ============================================================
dossier_ml <- file.path(DIR_DEV, "ml")   # [ported: path adapted]
dossier_s1 <- file.path(dossier_ml, "step1_simulations")
dossier_s2 <- file.path(dossier_ml, "step2_algorithm_selection")
if (!dir.exists(dossier_s2)) dir.create(dossier_s2, recursive = TRUE)

f_noiseless <- file.path(dossier_s1, "S1_sim_clean_noiseless.rds")
f_noisy10   <- file.path(dossier_s1, "S1_sim_clean_noisy10_LOQ.rds")
if (!file.exists(f_noiseless)) stop("Fichier Step 1 introuvable : ", f_noiseless)
if (!file.exists(f_noisy10))   stop("Fichier Step 1 introuvable : ", f_noisy10)

n_cores <- max(1L, min(parallel::detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
if (!is.finite(n_cores) || n_cores < 1L) n_cores <- 2L

cat("============================================================\n")
cat("ETAPE 2 : COMPARAISON DES 5 ALGORITHMES ML (BASE SIMULEE SEULE)\n")
cat(sprintf("Coeurs paralleles utilises : %d\n", n_cores))
cat("============================================================\n")

sim_clean <- readRDS(f_noiseless)
sim_noisy <- readRDS(f_noisy10)

# Verification stricte de l'alignement des identifiants entre les deux regimes
if (!identical(sim_clean$sim_id, sim_noisy$sim_id)) {
  stop("Desalignement des sim_id entre sim_clean et sim_noisy.")
}

afficher_bloc <- function(df, titre) {
  options(width = 250)
  cat("\n============================================================\n")
  cat(titre, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}

# ============================================================
# 1. PARTITION FIGEE 75% ENTRAINEMENT / 25% TEST SIMULE INTERNE
#    (Stratifiee sur source_model x quartiles d'AUC)
# ============================================================
set.seed(2026)
strata_df <- sim_clean %>%
  group_by(source_model) %>%
  mutate(auc_q = ntile(AUC_ref, 4)) %>%
  ungroup() %>%
  mutate(strata_key = paste0(source_model, "_Q", auc_q))

split_idx <- initial_split(strata_df, prop = 0.75, strata = strata_key)
train_ids <- training(split_idx)$sim_id
test_ids  <- testing(split_idx)$sim_id

saveRDS_safe(list(train_ids = train_ids, test_ids = test_ids, strata_df = select(strata_df, sim_id, source_model, strata_key)),
        file.path(dossier_s2, "S2_split_ids.rds"))

cat(sprintf("Partition figee : Train = %d profils (75%%) | Test simule interne = %d profils (25%%)\n",
            length(train_ids), length(test_ids)))

# ============================================================
# 2. CONSTRUCTION DES PREDICTEURS UNIVERSELS ET METRIQUES EXPLICITES
# ============================================================
build_universal_features <- function(df, times_vec) {
  t_cols <- paste0("C", times_vec)
  miss_c <- setdiff(t_cols, names(df))
  if (length(miss_c) > 0) stop("Colonnes de temps manquantes : ", paste(miss_c, collapse = ", "))

  C_mat <- as.matrix(df[, t_cols, drop = FALSE])
  C_pos <- pmax(C_mat, 0.05)
  K     <- ncol(C_mat)

  feat <- list(
    AMT     = df$AMT,
    log_AMT = log(df$AMT)
  )
  for (j in seq_len(K)) {
    tj <- gsub("\\.", "p", as.character(times_vec[j]))
    feat[[paste0("C_", tj)]]    <- C_mat[, j]
    feat[[paste0("logC_", tj)]] <- log(C_pos[, j])
  }
  if (K >= 2) {
    for (a in seq_len(K - 1)) {
      for (b in (a + 1):K) {
        ta <- gsub("\\.", "p", as.character(times_vec[a]))
        tb <- gsub("\\.", "p", as.character(times_vec[b]))
        feat[[paste0("dC_", tb, "_", ta)]]  <- C_mat[, b] - C_mat[, a]
        feat[[paste0("lrC_", tb, "_", ta)]] <- log(C_pos[, b] / C_pos[, a])
      }
    }
    dt_s  <- diff(times_vec)
    auc_p <- rowSums(sweep(0.5 * (C_mat[, -K, drop = FALSE] + C_mat[, -1, drop = FALSE]), 2, dt_s, "*"))
    feat[["auc_part"]]     <- auc_p
    feat[["log_auc_part"]] <- log(pmax(auc_p, 0.05))
  }

  X_tbl <- as_tibble(feat)
  bind_cols(
    tibble(
      sim_id       = df$sim_id,
      source_model = df$source_model,
      AUC_ref      = df$AUC_ref,
      log_AUC      = log(df$AUC_ref)
    ),
    X_tbl
  )
}

calc_eval_metrics <- function(pred_auc, ref_auc, src_mod, lbl) {
  ok <- is.finite(pred_auc) & is.finite(ref_auc) & pred_auc > 0 & ref_auc > 0
  p  <- pred_auc[ok]; r <- ref_auc[ok]; m <- src_mod[ok]
  pe <- (p - r) / r

  by_m <- tibble(pe = pe, m = m) %>%
    group_by(m) %>%
    summarise(rrmse_m = 100 * sqrt(mean(pe^2)), .groups = "drop")

  bind_cols(lbl, tibble(
    n_valid               = length(p),
    n_invalid             = sum(!ok),
    rho                   = round(cor(p, r, method = "spearman"), 4),
    rMPE_pct              = round(100 * mean(pe), 2),
    rMSE_sq               = round(mean(pe^2), 5),
    rRMSE_pct             = round(100 * sqrt(mean(pe^2)), 2),
    MdAPE_pct             = round(100 * median(abs(pe)), 2),
    out20_pct             = round(100 * mean(abs(pe) > 0.20), 1),
    worst_model_rRMSE_pct = round(max(by_m$rrmse_m), 2),
    worst_model_name      = by_m$m[which.max(by_m$rrmse_m)]
  ))
}

calc_by_model_metrics <- function(pred_auc, ref_auc, src_mod, lbl) {
  tibble(pred = pred_auc, ref = ref_auc, source_model = src_mod) %>%
    filter(is.finite(pred), is.finite(ref), pred > 0, ref > 0) %>%
    mutate(pe = (pred - ref) / ref) %>%
    group_by(source_model) %>%
    summarise(
      n         = n(),
      rMPE_pct  = round(100 * mean(pe), 2),
      rMSE_sq   = round(mean(pe^2), 5),
      rRMSE_pct = round(100 * sqrt(mean(pe^2)), 2),
      MdAPE_pct = round(100 * median(abs(pe)), 2),
      out20_pct = round(100 * mean(abs(pe) > 0.20), 1),
      .groups   = "drop"
    ) %>%
    bind_cols(lbl, .)
}

# ============================================================
# 3. SPECIFICATIONS DES 5 ALGORITHMES CANDIDATS
# ============================================================
specs_5 <- list(
  "1_XGBoost" = list(
    spec = boost_tree(
      mode = "regression", trees = tune(), tree_depth = tune(),
      learn_rate = tune(), min_n = tune(), mtry = tune(), sample_size = tune()
    ) %>% set_engine("xgboost", nthread = 1),
    grid_n = 15L
  ),
  "2_RandomForest" = list(
    spec = rand_forest(
      mode = "regression", trees = 500, mtry = tune(), min_n = tune()
    ) %>% set_engine("ranger", num.threads = 1),
    grid_n = 12L
  ),
  "3_SVM_RBF" = list(
    spec = svm_rbf(
      mode = "regression", cost = tune(), rbf_sigma = tune(), margin = tune()
    ) %>% set_engine("kernlab"),
    grid_n = 12L
  ),
  "4_MARS" = list(
    spec = mars(
      mode = "regression", num_terms = tune(), prod_degree = tune()
    ) %>% set_engine("earth"),
    grid_n = 12L
  ),
  "5_glmnet_LASSO" = list(
    spec = linear_reg(
      mode = "regression", penalty = tune(), mixture = 1
    ) %>% set_engine("glmnet"),
    grid_n = 25L
  )
)

# ============================================================
# 4. EXECUTION DES 4 SCENARIOS (2 REGIMES DE BRUIT x 2 GRILLES)
# ============================================================
scenarios <- list(
  list(name = "Noiseless_Full7",   regime = "Noiseless",   grid_lbl = "Full_7pts (0-1-2-3-4-6-8h)", data = sim_clean, times = c(0, 1, 2, 3, 4, 6, 8)),
  list(name = "Noisy10_Full7",     regime = "Noisy10_LOQ", grid_lbl = "Full_7pts (0-1-2-3-4-6-8h)", data = sim_noisy, times = c(0, 1, 2, 3, 4, 6, 8)),
  list(name = "Noiseless_Pilot3",  regime = "Noiseless",   grid_lbl = "Pilot_3pts (0-2-6h)",        data = sim_clean, times = c(0, 2, 6)),
  list(name = "Noisy10_Pilot3",    regime = "Noisy10_LOQ", grid_lbl = "Pilot_3pts (0-2-6h)",        data = sim_noisy, times = c(0, 2, 6))
)

cl <- makePSOCKcluster(n_cores)
registerDoParallel(cl)
on.exit({
  try(stopCluster(cl), silent = TRUE)
  foreach::registerDoSEQ()
}, add = TRUE)

all_perf_rows   <- list()
all_bymod_rows  <- list()
all_params_rows <- list()

t0_global <- Sys.time()

for (sc in scenarios) {
  message(sprintf("\n================ SCENARIO : %s [%s] ================",
                  sc$name, format(Sys.time(), "%H:%M:%S")))

  df_feat <- build_universal_features(sc$data, sc$times) %>%
    left_join(select(strata_df, sim_id, strata_key), by = "sim_id")

  df_tr <- df_feat %>% filter(sim_id %in% train_ids)
  df_te <- df_feat %>% filter(sim_id %in% test_ids)

  set.seed(2026)
  folds_tune <- vfold_cv(df_tr, v = 5, strata = strata_key)
  set.seed(2026)
  folds_cv10 <- vfold_cv(df_tr, v = 10, strata = strata_key)

  # Recette de pretraitement strictement estimee dans les plis
  rec_base <- recipe(log_AUC ~ ., data = select(df_tr, -strata_key)) %>%
    update_role(sim_id, source_model, AUC_ref, new_role = "ID") %>%
    step_zv(all_predictors()) %>%
    step_YeoJohnson(all_numeric_predictors()) %>%
    step_normalize(all_numeric_predictors())

  for (algo_nm in names(specs_5)) {
    t_a <- Sys.time()
    message(sprintf("  -> Tuning & evaluation : %s ...", algo_nm))

    wf <- workflow() %>%
      add_recipe(rec_base) %>%
      add_model(specs_5[[algo_nm]]$spec)

    set.seed(2026)
    tuned <- tryCatch(
      tune_grid(
        wf,
        resamples = folds_tune,
        grid      = specs_5[[algo_nm]]$grid_n,
        metrics   = metric_set(rmse),
        control   = control_grid(allow_par = TRUE, save_pred = FALSE, verbose = FALSE)
      ),
      error = function(e) {
        warning(sprintf("Echec tuning %s (%s) : %s", algo_nm, sc$name, e$message))
        NULL
      }
    )
    if (is.null(tuned)) next

    best_hp  <- select_best(tuned, metric = "rmse")
    final_wf <- finalize_workflow(wf, best_hp)

    # Sauvegarde des hyperparametres optimaux
    hp_str <- paste(names(best_hp)[names(best_hp) != ".config"],
                    signif(as.numeric(best_hp[1, names(best_hp) != ".config"]), 4),
                    sep = "=", collapse = "; ")
    all_params_rows[[length(all_params_rows) + 1]] <- tibble(
      Scenario = sc$name, Regime = sc$regime, Grille = sc$grid_lbl,
      Algorithme = algo_nm, Hyperparametres = hp_str
    )

    # 1) Evaluation CV 10-fold sur la partition Train (75%)
    set.seed(2026)
    rs10 <- fit_resamples(
      final_wf,
      resamples = folds_cv10,
      metrics   = metric_set(rmse),
      control   = control_resamples(save_pred = TRUE, allow_par = TRUE)
    )
    p_cv10 <- collect_predictions(rs10) %>%
      arrange(.row) %>%
      mutate(AUC_pred = exp(.pred))

    lbl_cv <- tibble(Scenario = sc$name, Regime = sc$regime, Grille = sc$grid_lbl,
                     Evaluation = "1_CV10_Train75", Algorithme = algo_nm)
    all_perf_rows[[length(all_perf_rows) + 1]] <- calc_eval_metrics(
      p_cv10$AUC_pred, df_tr$AUC_ref[p_cv10$.row], df_tr$source_model[p_cv10$.row], lbl_cv
    )

    # 2) Ajustement final sur Train (75%) -> Evaluation sur Test simule interne (25%)
    set.seed(2026)
    fit_tr <- fit(final_wf, data = select(df_tr, -strata_key))
    p_te   <- predict(fit_tr, new_data = select(df_te, -strata_key)) %>%
      mutate(AUC_pred = exp(.pred))

    lbl_te <- tibble(Scenario = sc$name, Regime = sc$regime, Grille = sc$grid_lbl,
                     Evaluation = "2_TestSim_25", Algorithme = algo_nm)
    all_perf_rows[[length(all_perf_rows) + 1]] <- calc_eval_metrics(
      p_te$AUC_pred, df_te$AUC_ref, df_te$source_model, lbl_te
    )
    all_bymod_rows[[length(all_bymod_rows) + 1]] <- calc_by_model_metrics(
      p_te$AUC_pred, df_te$AUC_ref, df_te$source_model,
      tibble(Scenario = sc$name, Regime = sc$regime, Grille = sc$grid_lbl, Algorithme = algo_nm)
    )

    message(sprintf("     Termine en %.1f s | Test25 rRMSE = %.2f%% | out20 = %.1f%%",
                    as.numeric(difftime(Sys.time(), t_a, units = "secs")),
                    tail(all_perf_rows, 1)[[1]]$rRMSE_pct,
                    tail(all_perf_rows, 1)[[1]]$out20_pct))
  }

  # Sauvegarde checkpoint apres chaque scenario
  write_csv(bind_rows(all_perf_rows),   file.path(dossier_s2, "S2_algo_comparison_CV10_and_Test25.csv"))
  write_csv(bind_rows(all_bymod_rows),  file.path(dossier_s2, "S2_algo_comparison_Test25_by_PopPK_model.csv"))
  write_csv(bind_rows(all_params_rows), file.path(dossier_s2, "S2_best_hyperparameters.csv"))
}

stopCluster(cl)
foreach::registerDoSEQ()

tab_perf   <- bind_rows(all_perf_rows)
tab_bymod  <- bind_rows(all_bymod_rows)
tab_params <- bind_rows(all_params_rows)

# ============================================================
# 5. FIGURE COMPARATIVE QUALITE PUBLICATION (TEST SIMULE INTERNE 25%)
# ============================================================
df_fig <- tab_perf %>%
  filter(Evaluation == "2_TestSim_25") %>%
  mutate(
    Algorithme = factor(Algorithme, levels = names(specs_5)),
    Panel = paste0(Grille, "\n", Regime)
  )

p_cmp <- ggplot(df_fig, aes(x = Algorithme, y = rRMSE_pct, fill = Algorithme)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_point(aes(y = worst_model_rRMSE_pct), color = "black", shape = 18, size = 3.0) +
  geom_text(aes(label = sprintf("%.1f%%\n(out20: %.1f%%)", rRMSE_pct, out20_pct)),
            vjust = -0.35, size = 2.9) +
  facet_wrap(~ Panel, scales = "free_y", ncol = 2) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(
    title = "Comparison of Five Candidate ML Algorithms on the Held-Out Simulated Test Set (25%)",
    subtitle = "Bars: overall relative RMSE (%) across 4 PopPK models | Black diamonds: worst-model rRMSE (%)",
    x = NULL,
    y = "Relative RMSE (%)",
    caption = "Models trained on log(AUC) with universal predictors only (dose + concentrations + differences/log-ratios)."
  ) +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))

ggsave(file.path(dossier_s2, "Fig_S2_Algorithm_Comparison_Test25.png"), p_cmp, width = 10, height = 7, dpi = 300)
ggsave(file.path(dossier_s2, "Fig_S2_Algorithm_Comparison_Test25.pdf"), p_cmp, width = 10, height = 7)

message(sprintf("\nEtape 2 terminee en %.1f min. Fichiers sauvegardes dans : %s",
                as.numeric(difftime(Sys.time(), t0_global, units = "mins")), dossier_s2))

afficher_bloc(tab_perf %>% filter(Evaluation == "1_CV10_Train75"),
              "1. PERFORMANCES CV 10-FOLD (TRAIN SIMULE 75%) : 5 ALGORITHMES x 4 SCENARIOS")
afficher_bloc(tab_perf %>% filter(Evaluation == "2_TestSim_25"),
              "2. PERFORMANCES TEST SIMULE INTERNE (25%) : 5 ALGORITHMES x 4 SCENARIOS")
afficher_bloc(tab_bymod %>% filter(Regime == "Noisy10_LOQ"),
              "3. ROBUSTESSE PAR MODELE PopPK SOURCE (TEST SIMULE 25%, REGIME BRUITE 10% + LOQ)")
afficher_bloc(tab_params,
              "4. HYPERPARAMETRES OPTIMAUX RETENUS PAR ALGORITHME")
})

# ---- Step 3: sampling-time importance and freezing of the 15 LSS (simulated data only) ----
local({
# ============================================================
# ETAPE 3 : IMPORTANCE DES TEMPS ET OPTIMISATION DES 15 LSS
# ALGORITHMES PARALLELES : SVM-RBF (Option A) & XGBoost regularise (Option B)
# REGIME D'OPTIMISATION : Noisy10_LOQ (10% CV + censure LOQ = 0.5 mg/L)
# GARDE-FOU : BASE TEST REELLE EXTERNE STRICTEMENT NON CHARGEE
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
# 0. CONFIGURATION, CHEMINS ET CHARGEMENT DES DONNEES SIMULEES
# ============================================================
dossier_ml <- file.path(DIR_DEV, "ml")   # [ported: path adapted]
dossier_s1 <- file.path(dossier_ml, "step1_simulations")
dossier_s2 <- file.path(dossier_ml, "step2_algorithm_selection")
dossier_s3 <- file.path(dossier_ml, "step3_LSS_optimisation")
if (!dir.exists(dossier_s3)) dir.create(dossier_s3, recursive = TRUE)

f_noisy10 <- file.path(dossier_s1, "S1_sim_clean_noisy10_LOQ.rds")
f_split   <- file.path(dossier_s2, "S2_split_ids.rds")
if (!file.exists(f_noisy10)) stop("Fichier Step 1 introuvable : ", f_noisy10)
if (!file.exists(f_split))   stop("Fichier partition Step 2 introuvable : ", f_split)

n_cores <- max(1L, min(detectCores(logical = FALSE) - 1L, 4L, na.rm = TRUE))
if (!is.finite(n_cores) || n_cores < 1L) n_cores <- 2L

sim_noisy <- readRDS(f_noisy10)
sp2       <- readRDS(f_split)
train_ids <- sp2$train_ids
test_ids  <- sp2$test_ids

df_tr_raw <- sim_noisy %>% filter(sim_id %in% train_ids) %>% arrange(sim_id)
df_te_raw <- sim_noisy %>% filter(sim_id %in% test_ids)  %>% arrange(sim_id)

cat("============================================================\n")
cat("ETAPE 3 : IMPORTANCE DES TEMPS & OPTIMISATION DES 15 LSS\n")
cat(sprintf("Train simule (75%%) : n = %d | Test simule interne (25%%) : n = %d | Coeurs : %d\n",
            nrow(df_tr_raw), nrow(df_te_raw), n_cores))
cat("GARDE-FOU ACTIF : BASE REELLE EXTERNE NON CHARGEE\n")
cat("============================================================\n")

afficher_bloc <- function(df, titre) {
  options(width = 250)
  cat("\n============================================================\n")
  cat(titre, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}

# Attribution deterministe de V plis strictement stratifies sur source_model (4 strates ~25%)
make_strat_folds <- function(src_vec, V = 5L, seed = 2026L) {
  set.seed(seed)
  fid <- integer(length(src_vec))
  for (m in sort(unique(src_vec))) {
    ix <- which(src_vec == m)
    fid[ix] <- sample(rep(seq_len(V), length.out = length(ix)))
  }
  fid
}

folds3_tr  <- make_strat_folds(df_tr_raw$source_model, V = 3L,  seed = 2026L)
folds5_tr  <- make_strat_folds(df_tr_raw$source_model, V = 5L,  seed = 2026L)
folds10_tr <- make_strat_folds(df_tr_raw$source_model, V = 10L, seed = 2026L)

# ============================================================
# 1. FONCTIONS DE FEATURES UNIVERSELLES SECURISEES, PRETRAITEMENT ET METRIQUES
# ============================================================
build_X_mat <- function(df, times_vec) {
  ts <- sort(times_vec)
  t_cols <- paste0("C", ts)
  C_mat <- as.matrix(df[, t_cols, drop = FALSE])
  C_pos <- pmax(C_mat, 0.25) # Plancher coherent avec LOQ/2 = 0.25 mg/L
  K <- ncol(C_mat)

  feat <- list(
    AMT     = df$AMT,
    log_AMT = log(df$AMT)
  )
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

# Standardisation strictement confinee au pli d'apprentissage + bornage anti-extrapolation
scale_fold <- function(X_tr, X_te, clip_z = 8.0) {
  mu  <- colMeans(X_tr)
  sds <- apply(X_tr, 2, sd)
  keep <- which(is.finite(sds) & sds > 1e-8)
  Xtr_s <- scale(X_tr[, keep, drop = FALSE], center = mu[keep], scale = sds[keep])
  Xte_s <- scale(X_te[, keep, drop = FALSE], center = mu[keep], scale = sds[keep])
  Xtr_s <- pmax(pmin(Xtr_s, clip_z), -clip_z)
  Xte_s <- pmax(pmin(Xte_s, clip_z), -clip_z)
  list(X_tr = Xtr_s, X_te = Xte_s, keep = keep, mu = mu[keep], sd = sds[keep])
}

fit_pred_svm <- function(X_tr, y_tr, X_te, cost_v, sigma_v, eps_v = 0.05) {
  sc <- scale_fold(X_tr, X_te)
  mod <- kernlab::ksvm(
    x = sc$X_tr, y = y_tr,
    type = "eps-svr", kernel = "rbfdot",
    kpar = list(sigma = sigma_v),
    C = cost_v, epsilon = eps_v, scaled = FALSE
  )
  as.numeric(kernlab::predict(mod, sc$X_te))
}

fit_pred_xgb <- function(X_tr, y_tr, X_te, max_depth = 4L, min_child = 15,
                         eta = 0.04, nrounds = 300L, subsample = 0.75, colsample = 0.75, lambda = 2) {
  dtr <- xgboost::xgb.DMatrix(data = X_tr, label = y_tr)
  dte <- xgboost::xgb.DMatrix(data = X_te)
  par <- list(
    objective = "reg:squarederror",
    max_depth = as.integer(max_depth),
    min_child_weight = min_child,
    eta = eta,
    subsample = subsample,
    colsample_bytree = colsample,
    lambda = lambda,
    nthread = 1L
  )
  mod <- xgboost::xgb.train(params = par, data = dtr, nrounds = as.integer(nrounds), verbose = 0)
  as.numeric(predict(mod, dte))
}

calc_lss_metrics <- function(pred_auc, ref_auc, src_mod, lbl) {
  ok <- is.finite(pred_auc) & is.finite(ref_auc) & pred_auc > 0 & ref_auc > 0
  p <- pred_auc[ok]; r <- ref_auc[ok]; m <- src_mod[ok]
  pe <- (p - r) / r
  rMPE  <- 100 * mean(pe)
  rMSE2 <- mean(pe^2)
  rRMSE <- 100 * sqrt(rMSE2)
  MdAPE <- 100 * median(abs(pe))
  out20 <- 100 * mean(abs(pe) > 0.20)
  by_m  <- tapply(pe, m, function(v) 100 * sqrt(mean(v^2)))
  worst_r <- max(by_m)
  worst_n <- names(which.max(by_m))
  pen_bias <- if (abs(rMPE) > 5.0) 5.0 * (abs(rMPE) - 5.0) else 0.0
  score <- 0.45 * rRMSE + 0.35 * out20 + 0.20 * worst_r + pen_bias

  data.frame(
    lbl,
    n_valid               = length(p),
    rho                   = round(cor(p, r, method = "spearman"), 4),
    rMPE_pct              = round(rMPE, 2),
    rMSE_sq               = round(rMSE2, 5),
    rRMSE_pct             = round(rRMSE, 2),
    MdAPE_pct             = round(MdAPE, 2),
    out20_pct             = round(out20, 1),
    worst_model_rRMSE_pct = round(worst_r, 2),
    worst_model_name      = worst_n,
    Score_LSS             = round(score, 3),
    stringsAsFactors      = FALSE
  )
}

calc_bymodel_df <- function(pred_auc, ref_auc, src_mod, lbl) {
  df_e <- tibble(pred = pred_auc, ref = ref_auc, source_model = src_mod) %>%
    filter(is.finite(pred), is.finite(ref), pred > 0, ref > 0) %>%
    mutate(pe = (pred - ref) / ref) %>%
    group_by(source_model) %>%
    summarise(
      n         = n(),
      rMPE_pct  = round(100 * mean(pe), 2),
      rRMSE_pct = round(100 * sqrt(mean(pe^2)), 2),
      MdAPE_pct = round(100 * median(abs(pe)), 2),
      out20_pct = round(100 * mean(abs(pe) > 0.20), 1),
      .groups   = "drop"
    )
  bind_cols(as_tibble(lbl), df_e)
}

# Demarrage du cluster parallele
cl <- makeCluster(n_cores)
clusterSetRNGStream(cl, 2026L)   # [ported: added - worker RNG was not seeded in the notebook]
clusterEvalQ(cl, {
  suppressPackageStartupMessages({
    library(kernlab)
    library(xgboost)
  })
})
on.exit(try(stopCluster(cl), silent = TRUE), add = TRUE)

t0_all <- Sys.time()

# ============================================================
# VOLET 1 (PHASE 4) : IMPORTANCE DES TEMPS DE PRELEVEMENT PAR PERMUTATION
# (Grille etendue 10 temps : 0, 0.3, 1, 2, 3, 4, 5, 6, 7, 8 h)
# ============================================================
message("\n=== VOLET 1 (PHASE 4) : IMPORTANCE DES TEMPS DE PRELEVEMENT (PERMUTATION) ===")
t_ext10 <- c(0, 0.3, 1, 2, 3, 4, 5, 6, 7, 8)
X_tr10  <- build_X_mat(df_tr_raw, t_ext10)
X_te10  <- build_X_mat(df_te_raw, t_ext10)
y_tr10  <- log(df_tr_raw$AUC_ref)
ref_te  <- df_te_raw$AUC_ref
src_te  <- df_te_raw$source_model

# Ajustement des 2 modeles complets 10 temps sur Train 75%
sc10 <- scale_fold(X_tr10, X_te10)
sig10 <- 0.8 / ncol(sc10$X_tr)
set.seed(2026)
mod_svm10 <- kernlab::ksvm(
  x = sc10$X_tr, y = y_tr10, type = "eps-svr", kernel = "rbfdot",
  kpar = list(sigma = sig10), C = 2.0, epsilon = 0.05, scaled = FALSE
)
set.seed(2026)
dtr10 <- xgboost::xgb.DMatrix(data = X_tr10, label = y_tr10)
mod_xgb10 <- xgboost::xgb.train(
  params = list(objective = "reg:squarederror", max_depth = 4L, min_child_weight = 15,
                eta = 0.03, subsample = 0.75, colsample_bytree = 0.75, lambda = 2, nthread = n_cores),
  data = dtr10, nrounds = 400L, verbose = 0
)

pred_svm10_base <- exp(as.numeric(kernlab::predict(mod_svm10, sc10$X_te)))
pred_xgb10_base <- exp(as.numeric(predict(mod_xgb10, xgboost::xgb.DMatrix(data = X_te10))))

rrmse_fn <- function(p, r) 100 * sqrt(mean(((p - r) / r)^2))
base_svm_all <- rrmse_fn(pred_svm10_base, ref_te)
base_xgb_all <- rrmse_fn(pred_xgb10_base, ref_te)
base_svm_mod <- tapply(seq_along(ref_te), src_te, function(ix) rrmse_fn(pred_svm10_base[ix], ref_te[ix]))
base_xgb_mod <- tapply(seq_along(ref_te), src_te, function(ix) rrmse_fn(pred_xgb10_base[ix], ref_te[ix]))

n_perm <- 10L
imp_rows <- list()

for (tj in t_ext10) {
  col_j <- paste0("C", tj)
  d_svm_all <- numeric(n_perm); d_xgb_all <- numeric(n_perm)
  d_svm_m   <- matrix(NA_real_, nrow = n_perm, ncol = 4)
  d_xgb_m   <- matrix(NA_real_, nrow = n_perm, ncol = 4)
  mods_nm   <- sort(unique(src_te))
  colnames(d_svm_m) <- mods_nm; colnames(d_xgb_m) <- mods_nm

  for (r in seq_len(n_perm)) {
    set.seed(20260 + round(tj * 100) + r)
    df_p <- df_te_raw
    df_p[[col_j]] <- sample(df_p[[col_j]])
    Xp   <- build_X_mat(df_p, t_ext10)
    Xp_s <- scale(Xp[, sc10$keep, drop = FALSE], center = sc10$mu, scale = sc10$sd)
    Xp_s <- pmax(pmin(Xp_s, 8.0), -8.0)

    ps <- exp(as.numeric(kernlab::predict(mod_svm10, Xp_s)))
    px <- exp(as.numeric(predict(mod_xgb10, xgboost::xgb.DMatrix(data = Xp))))

    d_svm_all[r] <- rrmse_fn(ps, ref_te) - base_svm_all
    d_xgb_all[r] <- rrmse_fn(px, ref_te) - base_xgb_all
    for (m in mods_nm) {
      ix <- which(src_te == m)
      d_svm_m[r, m] <- rrmse_fn(ps[ix], ref_te[ix]) - base_svm_mod[[m]]
      d_xgb_m[r, m] <- rrmse_fn(px[ix], ref_te[ix]) - base_xgb_mod[[m]]
    }
  }

  imp_rows[[length(imp_rows) + 1]] <- tibble(
    Algorithme = "SVM_RBF", Time_h = tj, Base_rRMSE_pct = round(base_svm_all, 2),
    Delta_rRMSE_mean = round(mean(d_svm_all), 3), Delta_rRMSE_sd = round(sd(d_svm_all), 3),
    Delta_Chen = round(mean(d_svm_m[, "Chen_2018"]), 3),
    Delta_Fromage = round(mean(d_svm_m[, "Fromage_2024"]), 3),
    Delta_S12 = round(mean(d_svm_m[, "S12_2026"]), 3),
    Delta_Winter = round(mean(d_svm_m[, "Winter_2008"]), 3)
  )
  imp_rows[[length(imp_rows) + 1]] <- tibble(
    Algorithme = "Reg_XGBoost", Time_h = tj, Base_rRMSE_pct = round(base_xgb_all, 2),
    Delta_rRMSE_mean = round(mean(d_xgb_all), 3), Delta_rRMSE_sd = round(sd(d_xgb_all), 3),
    Delta_Chen = round(mean(d_xgb_m[, "Chen_2018"]), 3),
    Delta_Fromage = round(mean(d_xgb_m[, "Fromage_2024"]), 3),
    Delta_S12 = round(mean(d_xgb_m[, "S12_2026"]), 3),
    Delta_Winter = round(mean(d_xgb_m[, "Winter_2008"]), 3)
  )
}

tab_imp <- bind_rows(imp_rows) %>% arrange(Algorithme, desc(Delta_rRMSE_mean))
write_csv(tab_imp, file.path(dossier_s3, "S3_Volet1_time_importance_permutation.csv"))
afficher_bloc(tab_imp, "VOLET 1 (PHASE 4) : IMPORTANCE DES TEMPS PAR PERMUTATION (DELTA rRMSE % SUR TEST25)")

# Figure S3.1 : Importance des temps
p_imp <- ggplot(tab_imp, aes(x = factor(Time_h), y = Delta_rRMSE_mean, fill = Algorithme)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68, alpha = 0.9) +
  geom_errorbar(aes(ymin = Delta_rRMSE_mean - Delta_rRMSE_sd, ymax = Delta_rRMSE_mean + Delta_rRMSE_sd),
                position = position_dodge(width = 0.75), width = 0.22, linewidth = 0.5) +
  scale_fill_manual(values = c("SVM_RBF" = "#08519C", "Reg_XGBoost" = "#D95F02")) +
  labs(
    title = "Sampling-Time Importance for MPA AUC Prediction (Raw-Level Permutation)",
    subtitle = "Increase in relative RMSE (%) on held-out simulated test set (25%, Noisy10 + LOQ) across 10 permutations",
    x = "Sampling time after dose (hours)",
    y = "Mean increase in rRMSE (%)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.title = element_blank())

ggsave(file.path(dossier_s3, "Fig_S3_1_Sampling_Time_Importance.png"), p_imp, width = 9, height = 5, dpi = 300)
ggsave(file.path(dossier_s3, "Fig_S3_1_Sampling_Time_Importance.pdf"), p_imp, width = 9, height = 5)

# ============================================================
# VOLET 2 (PHASE 5A) : CRIBLAGE EXHAUSTIF DES 91 LSS CLINIQUES
# (Grille routine 7 temps : 0, 1, 2, 3, 4, 6, 8 h | CV 5-fold stratifiee)
# ============================================================
message(sprintf("\n=== VOLET 2A : CRIBLAGE EXHAUSTIF 91 LSS CLINIQUES (SVM-RBF & REG-XGB) [%s] ===",
                format(Sys.time(), "%H:%M:%S")))

t_clin7 <- c(0, 1, 2, 3, 4, 6, 8)
combos_91 <- c(
  combn(t_clin7, 4, simplify = FALSE),
  combn(t_clin7, 3, simplify = FALSE),
  combn(t_clin7, 2, simplify = FALSE)
)

clusterExport(cl, varlist = c(
  "df_tr_raw", "df_te_raw", "folds5_tr", "folds10_tr", "folds3_tr", "combos_91",
  "build_X_mat", "scale_fold", "fit_pred_svm", "fit_pred_xgb", "calc_lss_metrics"
), envir = environment())

screen_res <- parLapply(cl, seq_along(combos_91), function(i) {
  ts   <- combos_91[[i]]
  lbls <- paste0(paste(ts, collapse = "-"), "h")
  n_pt <- length(ts)
  max_t <- max(ts)
  X_tr <- build_X_mat(df_tr_raw, ts)
  y_tr <- log(df_tr_raw$AUC_ref)
  sig_a <- 0.8 / ncol(X_tr)

  p_svm <- numeric(nrow(df_tr_raw))
  p_xgb <- numeric(nrow(df_tr_raw))
  for (f in 1:5) {
    tr <- which(folds5_tr != f); te <- which(folds5_tr == f)
    p_svm[te] <- exp(fit_pred_svm(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE],
                                  cost_v = 2.0, sigma_v = sig_a, eps_v = 0.05))
    p_xgb[te] <- exp(fit_pred_xgb(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE],
                                  max_depth = 4L, min_child = 15, eta = 0.04, nrounds = 280L))
  }
  r1 <- calc_lss_metrics(p_svm, df_tr_raw$AUC_ref, df_tr_raw$source_model,
                         data.frame(Algorithme = "SVM_RBF", n_pts = n_pt, LSS = lbls, max_time_h = max_t))
  r2 <- calc_lss_metrics(p_xgb, df_tr_raw$AUC_ref, df_tr_raw$source_model,
                         data.frame(Algorithme = "Reg_XGBoost", n_pts = n_pt, LSS = lbls, max_time_h = max_t))
  rbind(r1, r2)
})

tab_screen91 <- bind_rows(screen_res) %>% arrange(Algorithme, desc(n_pts), Score_LSS)
write_csv(tab_screen91, file.path(dossier_s3, "S3_Volet2_screening_91_clinical_CV5.csv"))
message(sprintf("Criblage 91 LSS termine [%s].", format(Sys.time(), "%H:%M:%S")))

# ============================================================
# VOLET 2 (PHASE 5B) : RAFFINAGE TOP 10 PAR TAILLE x ALGO (TUNING + CV10 + TEST25)
# ET GEL DES 15 MEILLEURES LSS PAR ALGO (AVEC OPTION B : >= 1 SCHEMA <= 6h)
# ============================================================
message(sprintf("\n=== VOLET 2B : RAFFINAGE TOP 10 (TUNING + CV10 + TEST25) & GEL DES 15 LSS [%s] ===",
                format(Sys.time(), "%H:%M:%S")))

# Selection des 10 finalistes par taille x algorithme (incluant au moins 3 schemas <= 6h)
pick_top10 <- function(df_sub) {
  ord_all   <- df_sub %>% arrange(Score_LSS)
  top_short <- ord_all %>% filter(max_time_h <= 6) %>% slice_head(n = 3)
  top_best  <- ord_all %>% slice_head(n = 10)
  bind_rows(top_best, top_short) %>%
    distinct(LSS, .keep_all = TRUE) %>%
    arrange(Score_LSS) %>%
    slice_head(n = 10)
}

cand_refine <- tab_screen91 %>%
  group_by(Algorithme, n_pts) %>%
  group_modify(~ pick_top10(.x)) %>%
  ungroup()

parse_lss_times <- function(s) as.numeric(strsplit(sub("h$", "", s), "-")[[1]])

clusterExport(cl, varlist = c("cand_refine", "parse_lss_times"), envir = environment())

ref_out <- parLapply(cl, seq_len(nrow(cand_refine)), function(i) {
  rw   <- cand_refine[i, ]
  algo <- rw$Algorithme
  ts   <- parse_lss_times(rw$LSS)
  X_tr <- build_X_mat(df_tr_raw, ts)
  X_te <- build_X_mat(df_te_raw, ts)
  y_tr <- log(df_tr_raw$AUC_ref)
  p_dim <- ncol(X_tr)

  if (algo == "SVM_RBF") {
    # Grille adaptative a 4 configurations (C x sigma/p)
    grid_hp <- expand.grid(
      cost_v  = c(1.0, 3.0),
      sigma_v = c(0.4 / p_dim, 1.2 / p_dim)
    )
    best_rmse <- Inf; best_hp <- NULL
    for (g in seq_len(nrow(grid_hp))) {
      pg <- numeric(nrow(df_tr_raw))
      for (f in 1:5) {
        tr <- which(folds5_tr != f); te <- which(folds5_tr == f)
        pg[te] <- fit_pred_svm(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE],
                               cost_v = grid_hp$cost_v[g], sigma_v = grid_hp$sigma_v[g], eps_v = 0.05)
      }
      rm_g <- sqrt(mean((pg - y_tr)^2))
      if (is.finite(rm_g) && rm_g < best_rmse) { best_rmse <- rm_g; best_hp <- grid_hp[g, ] }
    }

    # CV 10-fold stratifiee sur Train 75% (critere de classement et de gel)
    p_cv10 <- numeric(nrow(df_tr_raw))
    for (f in 1:10) {
      tr <- which(folds10_tr != f); te <- which(folds10_tr == f)
      p_cv10[te] <- exp(fit_pred_svm(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE],
                                     cost_v = best_hp$cost_v, sigma_v = best_hp$sigma_v, eps_v = 0.05))
    }
    # Confirmation sur Test simule interne (25%)
    p_te25 <- exp(fit_pred_svm(X_tr, y_tr, X_te, cost_v = best_hp$cost_v, sigma_v = best_hp$sigma_v, eps_v = 0.05))
    hp_str <- sprintf("C=%.1f; sigma=%.5f; eps=0.05", best_hp$cost_v, best_hp$sigma_v)
    hp_list <- list(cost_v = best_hp$cost_v, sigma_v = best_hp$sigma_v, eps_v = 0.05)

  } else {
    # Reg_XGBoost : 4 configurations regularisees (depth 3-5, min_child 10-25) + early stopping
    grid_hp <- expand.grid(max_depth = c(3L, 5L), min_child = c(10, 25))
    in_folds5 <- lapply(1:5, function(f) which(folds5_tr == f))
    dtr_all <- xgboost::xgb.DMatrix(data = X_tr, label = y_tr)
    best_rmse <- Inf; best_hp <- NULL; best_nr <- 300L

    for (g in seq_len(nrow(grid_hp))) {
      par_g <- list(objective = "reg:squarederror", max_depth = grid_hp$max_depth[g],
                    min_child_weight = grid_hp$min_child[g], eta = 0.03,
                    subsample = 0.75, colsample_bytree = 0.75, lambda = 2, nthread = 1L)
      cvx <- xgboost::xgb.cv(params = par_g, data = dtr_all, nrounds = 600L,
                             folds = in_folds5, early_stopping_rounds = 30L, verbose = 0)
      nr_g <- which.min(cvx$evaluation_log$test_rmse_mean)
      rm_g <- min(cvx$evaluation_log$test_rmse_mean)
      if (is.finite(rm_g) && rm_g < best_rmse) {
        best_rmse <- rm_g; best_hp <- grid_hp[g, ]; best_nr <- max(60L, as.integer(nr_g))
      }
    }

    p_cv10 <- numeric(nrow(df_tr_raw))
    for (f in 1:10) {
      tr <- which(folds10_tr != f); te <- which(folds10_tr == f)
      p_cv10[te] <- exp(fit_pred_xgb(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE],
                                     max_depth = best_hp$max_depth, min_child = best_hp$min_child,
                                     eta = 0.03, nrounds = best_nr))
    }
    p_te25 <- exp(fit_pred_xgb(X_tr, y_tr, X_te, max_depth = best_hp$max_depth,
                               min_child = best_hp$min_child, eta = 0.03, nrounds = best_nr))
    hp_str <- sprintf("depth=%d; min_child=%d; eta=0.03; nrounds=%d", best_hp$max_depth, best_hp$min_child, best_nr)
    hp_list <- list(max_depth = best_hp$max_depth, min_child = best_hp$min_child, eta = 0.03, nrounds = best_nr)
  }

  m_cv <- calc_lss_metrics(p_cv10, df_tr_raw$AUC_ref, df_tr_raw$source_model,
                           data.frame(Algorithme = algo, n_pts = rw$n_pts, LSS = rw$LSS,
                                      max_time_h = rw$max_time_h, Evaluation = "1_CV10_Train75",
                                      Hyperparams = hp_str))
  m_te <- calc_lss_metrics(p_te25, df_te_raw$AUC_ref, df_te_raw$source_model,
                           data.frame(Algorithme = algo, n_pts = rw$n_pts, LSS = rw$LSS,
                                      max_time_h = rw$max_time_h, Evaluation = "2_TestSim_25",
                                      Hyperparams = hp_str))
  list(perf = rbind(m_cv, m_te), pred_te = p_te25, hp = hp_list,
       meta = data.frame(Algorithme = algo, n_pts = rw$n_pts, LSS = rw$LSS, max_time_h = rw$max_time_h, stringsAsFactors = FALSE))
})

tab_ref_all <- bind_rows(lapply(ref_out, `[[`, "perf"))
write_csv(tab_ref_all, file.path(dossier_s3, "S3_Volet2_refined_Top10_CV10_and_Test25.csv"))

# Application stricte de la regle de selection sur CV10 (Train 75%) + Option B (>= 1 schema <= 6h)
select_top5_optionB <- function(df_cv) {
  ord <- df_cv %>% arrange(Score_LSS)
  top5 <- ord %>% slice_head(n = 5) %>% mutate(Selection_Note = "Top5_agnostique")
  if (!any(top5$max_time_h <= 6)) {
    best_short <- ord %>% filter(max_time_h <= 6) %>% slice_head(n = 1) %>%
      mutate(Selection_Note = "Option_B_court_<=6h")
    if (nrow(best_short) == 1) {
      top5 <- bind_rows(top5 %>% slice_head(n = 4), best_short)
    }
  }
  top5 %>% mutate(Rang_CV10 = row_number())
}

frozen_cv10 <- tab_ref_all %>%
  filter(Evaluation == "1_CV10_Train75") %>%
  group_by(Algorithme, n_pts) %>%
  group_modify(~ select_top5_optionB(.x)) %>%
  ungroup()

frozen_table <- frozen_cv10 %>%
  select(Algorithme, n_pts, Rang_CV10, LSS, max_time_h, Selection_Note, Hyperparams,
         CV10_rMPE = rMPE_pct, CV10_rRMSE = rRMSE_pct, CV10_out20 = out20_pct, CV10_Score = Score_LSS) %>%
  left_join(
    tab_ref_all %>%
      filter(Evaluation == "2_TestSim_25") %>%
      select(Algorithme, n_pts, LSS, Test25_rMPE = rMPE_pct, Test25_rRMSE = rRMSE_pct,
             Test25_MdAPE = MdAPE_pct, Test25_out20 = out20_pct, Test25_worst_rRMSE = worst_model_rRMSE_pct,
             Test25_worst_mod = worst_model_name),
    by = c("Algorithme", "n_pts", "LSS")
  ) %>%
  arrange(Algorithme, desc(n_pts), Rang_CV10)

# Detail par modele PopPK source sur Test25 pour chaque LSS figee
bymod_frozen_list <- list()
hp_frozen_map     <- list()
for (i in seq_along(ref_out)) {
  mt <- ref_out[[i]]$meta
  hit <- frozen_table %>% filter(Algorithme == mt$Algorithme, n_pts == mt$n_pts, LSS == mt$LSS)
  if (nrow(hit) == 1) {
    bymod_frozen_list[[length(bymod_frozen_list) + 1]] <- calc_bymodel_df(
      ref_out[[i]]$pred_te, df_te_raw$AUC_ref, df_te_raw$source_model,
      hit %>% select(Algorithme, n_pts, Rang_CV10, LSS)
    )
    hp_frozen_map[[paste(mt$Algorithme, mt$LSS, sep = "__")]] <- list(
      Algorithme = mt$Algorithme, n_pts = mt$n_pts, LSS = mt$LSS,
      times = parse_lss_times(mt$LSS), hp = ref_out[[i]]$hp
    )
  }
}
tab_frozen_bymod <- bind_rows(bymod_frozen_list)

write_csv(frozen_table,     file.path(dossier_s3, "S3_Volet2_FROZEN_15_LSS_per_algo.csv"))
write_csv(tab_frozen_bymod, file.path(dossier_s3, "S3_Volet2_FROZEN_15_LSS_by_PopPK_model.csv"))

# ============================================================
# VOLET 3 (PHASE 5C) : GRILLE ETENDUE 10 TEMPS (HORS ROUTINE : 0.3, 5, 7 h)
# ============================================================
message(sprintf("\n=== VOLET 3 : EXPLORATION GRILLE ETENDUE (TEMPS 0.3h, 5h, 7h) [%s] ===",
                format(Sys.time(), "%H:%M:%S")))

combos_ext_all <- c(
  combn(t_ext10, 4, simplify = FALSE),
  combn(t_ext10, 3, simplify = FALSE),
  combn(t_ext10, 2, simplify = FALSE)
)
# Filtrer les 284 combinaisons contenant au moins un temps hors routine (0.3, 5 ou 7 h)
combos_off <- combos_ext_all[vapply(combos_ext_all, function(v) any(v %in% c(0.3, 5, 7)), logical(1))]

clusterExport(cl, varlist = c("combos_off"), envir = environment())

off_screen <- parLapply(cl, seq_along(combos_off), function(i) {
  ts <- combos_off[[i]]
  X_tr <- build_X_mat(df_tr_raw, ts)
  y_tr <- log(df_tr_raw$AUC_ref)
  p_x  <- numeric(nrow(df_tr_raw))
  for (f in 1:3) {
    tr <- which(folds3_tr != f); te <- which(folds3_tr == f)
    p_x[te] <- exp(fit_pred_xgb(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE],
                                max_depth = 4L, min_child = 15, eta = 0.05, nrounds = 220L))
  }
  calc_lss_metrics(p_x, df_tr_raw$AUC_ref, df_tr_raw$source_model,
                   data.frame(n_pts = length(ts), LSS = paste0(paste(ts, collapse = "-"), "h"), max_time_h = max(ts)))
})

tab_off_scr <- bind_rows(off_screen)
top_off <- tab_off_scr %>%
  group_by(n_pts) %>%
  arrange(Score_LSS) %>%
  slice_head(n = 3) %>%
  ungroup()

# Garantir la presence explicite du schema publie 0.3-2-4h (Fromage et al., 2024)
if (!("0.3-2-4h" %in% top_off$LSS)) {
  top_off <- bind_rows(top_off, tab_off_scr %>% filter(LSS == "0.3-2-4h"))
}

clusterExport(cl, varlist = c("top_off"), envir = environment())
off_final <- parLapply(cl, seq_len(nrow(top_off)), function(i) {
  rw <- top_off[i, ]
  ts <- parse_lss_times(rw$LSS)
  X_tr <- build_X_mat(df_tr_raw, ts); X_te <- build_X_mat(df_te_raw, ts)
  y_tr <- log(df_tr_raw$AUC_ref); sig_a <- 0.8 / ncol(X_tr)

  p_svm_cv <- numeric(nrow(df_tr_raw)); p_xgb_cv <- numeric(nrow(df_tr_raw))
  for (f in 1:10) {
    tr <- which(folds10_tr != f); te <- which(folds10_tr == f)
    p_svm_cv[te] <- exp(fit_pred_svm(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE], cost_v = 2.0, sigma_v = sig_a))
    p_xgb_cv[te] <- exp(fit_pred_xgb(X_tr[tr, , drop = FALSE], y_tr[tr], X_tr[te, , drop = FALSE], max_depth = 4L, min_child = 15, eta = 0.03, nrounds = 350L))
  }
  p_svm_te <- exp(fit_pred_svm(X_tr, y_tr, X_te, cost_v = 2.0, sigma_v = sig_a))
  p_xgb_te <- exp(fit_pred_xgb(X_tr, y_tr, X_te, max_depth = 4L, min_child = 15, eta = 0.03, nrounds = 350L))

  rbind(
    calc_lss_metrics(p_svm_cv, df_tr_raw$AUC_ref, df_tr_raw$source_model, data.frame(Algorithme = "SVM_RBF",     n_pts = rw$n_pts, LSS = rw$LSS, Evaluation = "1_CV10_Train75")),
    calc_lss_metrics(p_svm_te, df_te_raw$AUC_ref, df_te_raw$source_model, data.frame(Algorithme = "SVM_RBF",     n_pts = rw$n_pts, LSS = rw$LSS, Evaluation = "2_TestSim_25")),
    calc_lss_metrics(p_xgb_cv, df_tr_raw$AUC_ref, df_tr_raw$source_model, data.frame(Algorithme = "Reg_XGBoost", n_pts = rw$n_pts, LSS = rw$LSS, Evaluation = "1_CV10_Train75")),
    calc_lss_metrics(p_xgb_te, df_te_raw$AUC_ref, df_te_raw$source_model, data.frame(Algorithme = "Reg_XGBoost", n_pts = rw$n_pts, LSS = rw$LSS, Evaluation = "2_TestSim_25"))
  )
})
stopCluster(cl)

tab_off_final <- bind_rows(off_final) %>% arrange(Evaluation, desc(n_pts), Algorithme, Score_LSS)
write_csv(tab_off_final, file.path(dossier_s3, "S3_Volet3_extended_10times_offroutine.csv"))

saveRDS_safe(list(
  frozen_table  = frozen_table,
  hp_frozen_map = hp_frozen_map,
  top_off_lss   = top_off$LSS
), file.path(dossier_s3, "S3_frozen_LSS_objects.rds"))

# ============================================================
# FIGURE S3.2 : COMPARAISON DES 15 LSS FIGEES (SVM-RBF VS REG-XGBOOST, TEST25)
# ============================================================
df_p2 <- frozen_table %>%
  mutate(
    Size_lbl = factor(paste0(n_pts, " samples"), levels = c("4 samples", "3 samples", "2 samples")),
    LSS_ord  = paste0(LSS, " (#", Rang_CV10, ")")
  )

p_lss <- ggplot(df_p2, aes(x = reorder(LSS, -Test25_rRMSE), y = Test25_rRMSE, fill = Algorithme)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7, alpha = 0.9) +
  geom_hline(yintercept = 20, linetype = "dashed", color = "#CB181D", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%", Test25_rRMSE)),
            position = position_dodge(width = 0.78), hjust = -0.15, size = 2.8) +
  coord_flip() +
  facet_wrap(~ Size_lbl, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("SVM_RBF" = "#08519C", "Reg_XGBoost" = "#D95F02")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    title = "Top 5 Frozen Clinical LSS per Size (4, 3, and 2 Samples): SVM-RBF vs Regularized XGBoost",
    subtitle = "Held-out simulated test set (25%, n = 1,445, Noisy10 + LOQ) | Red dashed line: 20% rRMSE threshold",
    x = NULL, y = "Relative RMSE (%)"
  ) +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "top", legend.title = element_blank())

ggsave(file.path(dossier_s3, "Fig_S3_2_Top15_LSS_SVM_vs_XGB.png"), p_lss, width = 9.5, height = 9, dpi = 300)
ggsave(file.path(dossier_s3, "Fig_S3_2_Top15_LSS_SVM_vs_XGB.pdf"), p_lss, width = 9.5, height = 9)

message(sprintf("\nEtape 3 terminee en %.1f min. Sorties dans : %s",
                as.numeric(difftime(Sys.time(), t0_all, units = "mins")), dossier_s3))

afficher_bloc(frozen_table %>% filter(Algorithme == "SVM_RBF"),
              "VOLET 2 : TOP 15 LSS FIGEES (5x4pts, 5x3pts, 5x2pts) - SVM_RBF")
afficher_bloc(frozen_table %>% filter(Algorithme == "Reg_XGBoost"),
              "VOLET 2 : TOP 15 LSS FIGEES (5x4pts, 5x3pts, 5x2pts) - REG_XGBOOST")
afficher_bloc(tab_off_final %>% filter(Evaluation == "2_TestSim_25"),
              "VOLET 3 : MEILLEURES LSS HORS ROUTINE (0.3h, 5h, 7h) SUR TEST SIMULE 25%")
})
  }), finally = stop_log(log_con))
}
