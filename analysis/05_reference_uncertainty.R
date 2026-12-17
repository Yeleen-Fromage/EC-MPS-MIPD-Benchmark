# =============================================================================
# 05_reference_uncertainty - Intrinsic error of the noncompartmental reference
# -----------------------------------------------------------------------------
# Part A: truncation of complete development profiles at 8 h and 6 h.
# Part B: simulation under S12 at the held-out sampling times (0-40.6% noise).
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 3; part A ported from myfo_nov_26_nouveau_modele.Rmd, chunk "DIAGNOSTIC 1").
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("05_reference_uncertainty")
load_obj("res_te", "obs_te_by")
sp_s12 <- load_s12_spec(F_S12_POP)
# -----------------------------------------------------------------------------
# Part A - Truncation of complete development profiles (> 9 h with C0)
# Source: myfo_nov_26_nouveau_modele.Rmd, chunk 'DIAGNOSTIC 1 : ERREUR PURE DE LA
# REFERENCE EXTRAPOLEE' (verbatim; note that this NCA does not average duplicated times).
# -----------------------------------------------------------------------------
local({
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
# 1. CHARGEMENT DES DONNEES ET PARAMETRES S12
# ============================================================
df_v4 <- lire_mlx(F_TRAIN_V4)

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

calc_nca_detail <- function(t_v, c_v, ii = 12) {
  o <- order(t_v); t_v <- t_v[o]; c_v <- c_v[o]
  has_c0 <- any(abs(t_v) <= 1e-4); t_last <- max(t_v)
  c0_v <- if (has_c0) c_v[1] else c_v[length(c_v)]
  tc <- t_v; cc <- c_v
  if (!has_c0) { tc <- c(0, tc); cc <- c(c0_v, cc) }
  if (t_last < ii - 1e-4) { tc <- c(tc, ii); cc <- c(cc, c0_v) }
  dt <- diff(tc); c1 <- cc[-length(cc)]; c2 <- cc[-1]
  slin <- 0.5 * dt * (c1 + c2)
  sld  <- ifelse(c2 < c1 & c1 > 0 & c2 > 0, dt * (c1 - c2) / log(c1 / c2), slin)
  auc_ld <- sum(sld)
  pct_ex <- if (t_last < ii - 1e-4) 100 * sld[length(sld)] / auc_ld else 0

  # Si profil complet (>9h avec C0), calculer aussi la fermeture tronquee a 8h (et a 6h)
  auc_trunc8 <- NA_real_; auc_trunc6 <- NA_real_
  if (has_c0 && t_last > 9) {
    for (T_tr in c(8, 6)) {
      idx <- which(t_v <= T_tr + 0.25)
      if (length(idx) >= 3 && max(t_v[idx]) >= T_tr - 0.25) {
        ttr <- c(t_v[idx], ii); ctr <- c(c_v[idx], c0_v)
        dtr <- diff(ttr); a_tr <- ctr[-length(ctr)]; b_tr <- ctr[-1]
        s_l <- 0.5 * dtr * (a_tr + b_tr)
        val <- sum(ifelse(b_tr < a_tr & a_tr > 0 & b_tr > 0, dtr * (a_tr - b_tr) / log(a_tr / b_tr), s_l))
        if (T_tr == 8) auc_trunc8 <- val else auc_trunc6 <- val
      }
    }
  }
  tibble(
    AUC_logdown = auc_ld, pct_extrap = pct_ex, Tmax_obs = t_v[which.max(c_v)],
    t_last = t_last, has_c0 = has_c0, profil_complet = has_c0 & t_last > 9,
    AUC_trunc8 = auc_trunc8, AUC_trunc6 = auc_trunc6
  )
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
  group_by(ID, OCC) %>% reframe(calc_nca_detail(TIME, DV_eff, ii = 12)) %>%
  left_join(meta_occ, by = c("ID", "OCC")) %>%
  filter(!is.na(AMT_dose), AUC_logdown > 0)

obs_806 <- obs_all %>% semi_join(res_806, by = c("ID", "OCC"))
obs_by_occ <- obs_806 %>% mutate(key = paste(ID, OCC, sep = "_")) %>%
  group_split(key) %>% setNames(map_chr(., ~ .x$key[1]))

# ============================================================
# DIAGNOSTIC 1 : ERREUR PURE DE LA REFERENCE EXTRAPOLEE (SUR PROFILS COMPLETS > 9H)
# ============================================================
cp_df <- res_806 %>% filter(profil_complet)
tab_ref_err <- bind_rows(
  calc_met(cp_df$AUC_trunc8, cp_df$AUC_logdown, tibble(Troncature = "Profils complets tronques a 8h + fermeture C0")),
  calc_met(cp_df$AUC_trunc6, cp_df$AUC_logdown, tibble(Troncature = "Profils complets tronques a 6h + fermeture C0"))
)
print_block(tab_ref_err, "DIAGNOSTIC 1 : ERREUR PURE DE LA FERMETURE SUR C0 (SANS MODELE POPPK)")
  write_csv_safe(tab_ref_err, file.path(DIR_TABLES, "TableS3a_Reference_Truncation_Error_Development.csv"))
})

# -----------------------------------------------------------------------------
# Part B - Simulation of the reference error under S12 (noise grid 0 to 40.6%)
# -----------------------------------------------------------------------------

# Simulate 1,015 realistic profiles (5 replicates x 203 hold-out timestamp designs) using exact S12
# across a noise grid from 0% (pure extrapolation) to 40.6% (full Monolix residual error).
set.seed(MASTER_SEED)
n_r_s12  <- length(sp_s12$idx_R)
n_rep_n1 <- 5L
sig_grid <- c(0.0, 0.10, 0.15, 0.20, 0.25, sp_s12$a_err)

sim_n1_base <- vector("list", nrow(res_te))
for (k in seq_len(nrow(res_te))) {
  sub <- obs_te_by[[paste(res_te$ID[k], res_te$OCC[k], sep = "_")]]
  t_k <- sort(sub$TIME); lm_k <- get_lm_s12(res_te[k, ], sp_s12); amt_k <- res_te$AMT[k]
  eta_k <- pmax(pmin(matrix(rnorm(n_rep_n1 * n_r_s12), n_rep_n1, n_r_s12) %*% sp_s12$L_sig, 5.5), -5.5)
  lp_k  <- matrix(rep(lm_k, each = n_rep_n1), nrow = n_rep_n1)
  lp_k[, sp_s12$idx_R] <- lp_k[, sp_s12$idx_R] + eta_k
  pm_k  <- exp(lp_k)
  C_tr  <- matrix(NA_real_, nrow = n_rep_n1, ncol = length(t_k))
  for (j in seq_along(t_k)) C_tr[, j] <- cc_s12_exact_mat(t_k[j], pm_k, amt_k, sp_s12$db1_fix, tau = 12)
  sim_n1_base[[k]] <- list(t = t_k, C = C_tr, auc_true = amt_k / pm_k[, 1])
}

tab_nca_bias <- map_dfr(sig_grid, function(sg) {
  set.seed(MASTER_SEED + round(sg * 1000))
  pe_nca <- numeric(0); pe_or_ld <- numeric(0); pe_or_lin <- numeric(0); pe_or_nc0 <- numeric(0)
  for (k in seq_along(sim_n1_base)) {
    sb <- sim_n1_base[[k]]
    C_use <- if (sg > 0) {
      cn <- sb$C * exp(matrix(rnorm(length(sb$C), 0, sg), nrow = nrow(sb$C)))
      ifelse(cn < 0.5, 0.25, cn)
    } else sb$C
    for (r in seq_len(nrow(C_use))) {
      nc <- calc_nca_all(sb$t, C_use[r, ], ii = 12)
      at <- sb$auc_true[r]
      pe_nca    <- c(pe_nca,    (nc$AUC_logdown - at) / at)
      pe_or_ld  <- c(pe_or_ld,  (at - nc$AUC_logdown) / nc$AUC_logdown)
      pe_or_lin <- c(pe_or_lin, (at - nc$AUC_lin) / nc$AUC_lin)
      pe_or_nc0 <- c(pe_or_nc0, (at - nc$AUC_12_noC0_tail) / nc$AUC_12_noC0_tail)
    }
  }
  tibble(
    Noise_Sigma           = round(sg, 3),
    NCA_vs_True_rMPE_pct  = round(100 * mean(pe_nca), 2),
    NCA_vs_True_Med_pct   = round(100 * median(pe_nca), 2),
    NCA_vs_True_rRMSE_pct = round(100 * sqrt(mean(pe_nca^2)), 2),
    Oracle_vs_LogDown_MPE = round(100 * mean(pe_or_ld), 2),
    Oracle_vs_LogDown_rRMSE = round(100 * sqrt(mean(pe_or_ld^2)), 2),
    Oracle_vs_LogDown_out20 = round(100 * mean(abs(pe_or_ld) > 0.20), 1),
    Oracle_vs_Linear_MPE  = round(100 * mean(pe_or_lin), 2),
    Oracle_vs_NoC0_MPE    = round(100 * mean(pe_or_nc0), 2)
  )
})

write_csv_safe(tab_nca_bias, file.path(DIR_TABLES, "TableS3_Reference_NCA_Bias_Noise_Grid.csv"))
show_table(tab_nca_bias, "Supplementary Table S3. Simulated Reference NCA Bias and Irreducible Oracle Error Floor")

stop_log(log_con)
