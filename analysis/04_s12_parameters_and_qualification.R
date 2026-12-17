# =============================================================================
# 04_s12_parameters_and_qualification - Table 2 and hold-out qualification of model S12 (pcVPC, NPDE)
# -----------------------------------------------------------------------------
# Exports the frozen S12 population parameters (with SE/RSE when available) and
# runs the prediction-corrected VPC and NPDE on the held-out cohort.
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (core-utilities line 429 and section 2).
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("04_s12_parameters_and_qualification")
load_obj("res_te", "obs_te_by")
sp_s12 <- load_s12_spec(F_S12_POP)
# Table 2 - frozen population parameters (Benchmarking notebook, line 429)
write_csv_safe(sp_s12$raw_table, file.path(DIR_TABLES, "Table2_S12_Frozen_Population_Parameters.csv"))
show_table(sp_s12$raw_table, "Table 2. Frozen Population Pharmacokinetic Parameters of Model S12")

# SE and RSE from the Monolix linearised Fisher information matrix, when available
# (file written by analysis/development/02_s12_estimation_monolix.R)
if (!is.null(F_S12_FIM) && file.exists(F_S12_FIM)) {
  tab2_fim <- readr::read_csv(F_S12_FIM, show_col_types = FALSE)
  write_csv_safe(tab2_fim, file.path(DIR_TABLES, "Table2b_S12_Parameters_SE_RSE_FIM_linearisation.csv"))
  show_table(tab2_fim, "Table 2b. S12 parameters with SE and RSE (linearisation)")
} else {
  message("fim_lin_resume.csv not found: Table 2 exported without SE/RSE.")
}

# Sex coding check (0 = male, 1 = female; unknown sex -> reference category)
print_block(tibble(Parameter = names(sp_s12$betas_cl), Estimate = unname(sp_s12$betas_cl),
                   Ratio_CL_F = round(exp(unname(sp_s12$betas_cl)), 3)),
            "Covariate effects on log CL/F (SEX_0 = 1_Sex0 means male)")


run_pcvpc_npde_s12 <- function(df_meta, obs_list, sp, n_sim = 500L) {
  obs_df <- map_dfr(seq_len(nrow(df_meta)), function(k) {
    sub <- obs_list[[paste(df_meta$ID[k], df_meta$OCC[k], sep = "_")]]
    if (is.null(sub)) return(NULL)
    sub %>% mutate(AMT = df_meta$AMT[k], row_k = k)
  })
  n_o <- nrow(obs_df); n_r <- length(sp$idx_R)
  pred_typ <- numeric(n_o)
  sim_mat  <- matrix(NA_real_, nrow = n_sim, ncol = n_o)

  set.seed(MASTER_SEED)
  for (rk in unique(obs_df$row_k)) {
    idx_o <- which(obs_df$row_k == rk)
    lm_k  <- get_lm_s12(df_meta[rk, ], sp)
    amt_k <- df_meta$AMT[rk]
    pred_typ[idx_o] <- cc_s12_exact_vec(obs_df$TIME[idx_o], exp(lm_k), amt_k, sp$db1_fix, tau = 12)

    eta_k <- pmax(pmin(matrix(rnorm(n_sim * n_r), n_sim, n_r) %*% sp$L_sig, 5.5), -5.5)
    lp_k  <- matrix(rep(lm_k, each = n_sim), nrow = n_sim)
    lp_k[, sp$idx_R] <- lp_k[, sp$idx_R] + eta_k
    pm_k  <- exp(lp_k)
    for (ii in idx_o) {
      cj <- cc_s12_exact_mat(obs_df$TIME[ii], pm_k, amt_k, sp$db1_fix, tau = 12)
      cs <- cj * exp(rnorm(n_sim, 0, sp$a_err))
      sim_mat[, ii] <- ifelse(cs < 0.5, 0.25, cs)
    }
  }

  obs_df <- obs_df %>%
    mutate(
      PRED_typ = pred_typ,
      bin_t = cut(TIME, breaks = c(-0.01, 0.5, 1.5, 2.5, 3.5, 5.0, 7.0, 8.5, 12.5),
                  labels = c(0, 1, 2, 3, 4, 6, 8, 10.5)),
      bin_num = as.numeric(as.character(bin_t))
    ) %>%
    group_by(bin_num) %>%
    mutate(PRED_bin = median(PRED_typ, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(fac_pc = PRED_bin / PRED_typ, DV_pc = DV_eff * fac_pc)

  y_obs <- obs_df$DV_eff
  pde   <- vapply(seq_len(n_o), function(j) {
    (sum(sim_mat[, j] < y_obs[j]) + 0.5 * sum(sim_mat[, j] == y_obs[j]) + 0.5) / (n_sim + 1)
  }, numeric(1))
  obs_df$NPDE <- qnorm(pmin(pmax(pde, 1e-4), 1 - 1e-4))

  sim_pc <- sweep(sim_mat, 2, obs_df$fac_pc, "*")
  vpc_df <- map_dfr(sort(unique(obs_df$bin_num)), function(bn) {
    ix <- which(obs_df$bin_num == bn)
    qo <- quantile(obs_df$DV_pc[ix], c(0.05, 0.50, 0.95), na.rm = TRUE)
    qs <- apply(sim_pc[, ix, drop = FALSE], 1, quantile, probs = c(0.05, 0.50, 0.95), na.rm = TRUE)
    tibble(
      bin_h = bn, n_obs = length(ix),
      obs_05 = qo[1], obs_50 = qo[2], obs_95 = qo[3],
      sim05_lo = quantile(qs[1, ], 0.025), sim05_hi = quantile(qs[1, ], 0.975),
      sim50_lo = quantile(qs[2, ], 0.025), sim50_hi = quantile(qs[2, ], 0.975),
      sim95_lo = quantile(qs[3, ], 0.025), sim95_hi = quantile(qs[3, ], 0.975),
      NPDE_mean = round(mean(obs_df$NPDE[ix]), 3),
      NPDE_sd   = round(sd(obs_df$NPDE[ix]), 3),
      Pct_in_PI90 = round(100 * mean(abs(obs_df$NPDE[ix]) <= 1.645), 1)
    )
  })
  list(vpc = vpc_df, obs = obs_df)
}

qual_te <- run_pcvpc_npde_s12(res_te, obs_te_by, sp_s12, n_sim = 500L)
write_csv_safe(qual_te$vpc, file.path(DIR_TABLES, "TableS2_S12_HoldOut_pcVPC_NPDE_by_TimeBin.csv"))
show_table(qual_te$vpc %>% mutate(across(where(is.numeric), ~ round(.x, 2))),
           "Supplementary Table S2. Model S12 Hold-Out pcVPC and NPDE Diagnostics (500 Simulations)")

p_vpc_lin <- ggplot(qual_te$vpc, aes(x = bin_h)) +
  geom_ribbon(aes(ymin = sim05_lo, ymax = sim05_hi), fill = "#9ECAE1", alpha = 0.45) +
  geom_ribbon(aes(ymin = sim50_lo, ymax = sim50_hi), fill = "#FCBBA1", alpha = 0.55) +
  geom_ribbon(aes(ymin = sim95_lo, ymax = sim95_hi), fill = "#9ECAE1", alpha = 0.45) +
  geom_line(aes(y = obs_05), color = "#08519C", linewidth = 0.75) +
  geom_line(aes(y = obs_50), color = "#CB181D", linewidth = 0.90) +
  geom_line(aes(y = obs_95), color = "#08519C", linewidth = 0.75) +
  geom_point(aes(y = obs_50), color = "#CB181D", size = 1.8) +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8, 10, 12)) +
  labs(title = "A. Hold-Out pcVPC (5th, 50th, 95th Percentiles)", x = "Time post-dose (h)", y = "Prediction-corrected MPA (mg/L)") +
  theme_pub

p_npde_t <- ggplot(qual_te$obs, aes(x = TIME, y = NPDE)) +
  geom_hline(yintercept = c(-1.96, 0, 1.96), linetype = c("dashed", "solid", "dashed"), color = "grey45") +
  geom_point(alpha = 0.25, size = 1.0, color = "#08519C") +
  geom_smooth(method = "loess", se = FALSE, color = "#CB181D", linewidth = 0.85) +
  coord_cartesian(ylim = c(-4, 4)) +
  scale_x_continuous(breaks = c(0, 2, 4, 6, 8, 10, 12)) +
  labs(title = "B. Hold-Out NPDE vs Time (n = 1,440)", x = "Time post-dose (h)", y = "NPDE") +
  theme_pub

fig2 <- p_vpc_lin + p_npde_t
if (isTRUE(getOption("mipd.show_plots", FALSE))) print(fig2)   # display only (figures are saved below)
ggsave_safe(file.path(DIR_FIGURES, "Figure2_S12_HoldOut_pcVPC_NPDE.png"), fig2, width = 10.5, height = 4.6, dpi = 300, bg = "white")
ggsave_safe(file.path(DIR_FIGURES, "Figure2_S12_HoldOut_pcVPC_NPDE.pdf"), fig2, width = 10.5, height = 4.6, bg = "white")
save_obj(qual_te)

stop_log(log_con)
