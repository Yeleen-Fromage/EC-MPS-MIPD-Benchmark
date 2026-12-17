# =============================================================================
# tests/make_synthetic_data.R - SYNTHETIC data to test the pipeline end to end
# -----------------------------------------------------------------------------
# The real patient data cannot be shared. This script writes small, entirely
# SIMULATED datasets with the same structure as the real files, so that anyone
# can check that the pipeline runs. Results obtained on these data have NO
# scientific meaning. Usage, from the repository root:
#   Rscript tests/make_synthetic_data.R
#   then use tests/config_synthetic.R as config/config.R
# =============================================================================
suppressPackageStartupMessages(library(tidyverse))
source("R/io_utils.R"); source("R/s12_engine.R")

out <- "tests/synthetic_data"
if (dir.exists(out)) stop("tests/synthetic_data already exists: delete it first to regenerate.")
dir.create(out, recursive = TRUE)
dir.create(file.path(out, "S12_omB060_monoErr"))
set.seed(1)

# --- Population parameters (values of the same order as the published model) ---
pp <- tribble(~parameter, ~value,
  "CL_F_pop", 7.875, "beta_pop", 0.095, "d_alpha_pop", 1.90, "u_fa_pop", 0.598, "u_f1_pop", 2.696,
  "u_t1_pop", 0.578, "sh2_pop", 50.29, "db2_pop", 2.23,
  "beta_CL_F_PG_early_clean", 0.929, "beta_CL_F_IND_clean_1_Foie", 0.302,
  "beta_CL_F_IND_clean_2_CoeurPoumon", 0.237, "beta_CL_F_IND_clean_3_Autre", 0.354,
  "beta_CL_F_SEX_0_1_Sex0", 0.142, "beta_CL_F_COT_ciclo_1_Ciclo", 0.222,
  "omega_CL_F", 0.374, "omega_beta", 0.60, "omega_u_f1", 0.589, "omega_u_t1", 0.849, "omega_db2", 0.313,
  "gamma_CL_F", 0.351, "gamma_u_f1", 1.555, "gamma_u_t1", 1.472, "a", 0.406)
f_pop <- file.path(out, "S12_omB060_monoErr", "populationParameters.txt")
readr::write_csv(pp, f_pop)
sp <- load_s12_spec(f_pop)

make_patients <- function(ids, hub_p_lyon) {
  tibble(ID = ids,
         X_AGE = round(runif(length(ids), 10, 75), 1),
         X_SEX = sample(c("0", "1"), length(ids), TRUE, c(0.3, 0.7)),
         X_indication = sample(c("1", "2", "3", "4"), length(ids), TRUE, c(0.85, 0.09, 0.03, 0.03)),
         X_postgreffe = round(rexp(length(ids), 1 / 600)),
         X_COT_CICLO = sample(c("0", "1"), length(ids), TRUE, c(0.9, 0.1)),
         X_COT_ABS = "0",
         SOURCE = sample(c("Lyon", "Limoges"), length(ids), TRUE, c(hub_p_lyon, 1 - hub_p_lyon))) %>%
    mutate(X_assayMethod = ifelse(SOURCE == "Lyon", "2", "1"))
}

simulate_occ <- function(pat, occ, rich = TRUE, flat = FALSE) {
  amt <- if (flat) 180 else sample(c(180, 360, 540, 720, 1080), 1, prob = c(0.12, 0.39, 0.19, 0.25, 0.05))
  rw <- tibble(PG_early_clean = ifelse(pat$X_indication == "4", 0, exp(-pat$X_postgreffe / 60)),
               IND_clean = c("1" = "0_Rein", "2" = "1_Foie", "3" = "2_CoeurPoumon", "4" = "3_Autre")[[pat$X_indication]],
               SEX_0 = ifelse(pat$X_SEX == "0", "1_Sex0", "0_Ref"),
               COT_ciclo = ifelse(pat$X_COT_CICLO == "1", "1_Ciclo", "0_NonCiclo"))
  lm <- get_lm_s12(rw, sp)
  eta <- as.vector(rnorm(length(sp$idx_R)) %*% sp$L_sig)
  lm[sp$idx_R] <- lm[sp$idx_R] + pmax(pmin(eta, 3), -3)
  if (flat) lm[1] <- lm[1] + 2.5
  assign("indiv_store", c(get("indiv_store", envir = .GlobalEnv),
                          list(c(id = pat$ID, occ = occ, setNames(exp(lm), sp$p8_names)))), envir = .GlobalEnv)
  t_base <- if (rich) c(0, 0.5, 1, 2, 3, 4, 6, 8) else c(0, 1, 2, 4)
  if (rich && runif(1) < 0.15) t_base <- c(t_base, 10, 12)
  if (rich && runif(1) < 0.10) t_base <- setdiff(t_base, 1)
  t_obs <- ifelse(t_base == 0, 0, round(t_base + runif(length(t_base), -0.15, 0.15), 2))
  conc <- cc_s12_exact_vec(t_obs, exp(lm), amt, sp$db1_fix, tau = 12) * exp(rnorm(length(t_obs), 0, 0.30))
  cens <- as.integer(conc < 0.5)
  dv <- ifelse(cens == 1L, 0.5, round(conc, 3))
  obs <- tibble(TIME = t_obs, DV = as.character(dv), MDV = "0", CENS = as.character(cens),
                LIMIT = ifelse(cens == 1L, "0", "."), AMT = ".", SS = ".", II = ".")
  dose <- tibble(TIME = 0, DV = ".", MDV = "1", CENS = "0", LIMIT = ".", AMT = as.character(amt), SS = "1", II = "12")
  rows <- bind_rows(dose, obs) %>% mutate(ID = pat$ID, OCC = occ, .before = 1)
  bind_cols(rows, pat[rep(1, nrow(rows)), setdiff(names(pat), "ID")])
}

simulate_set <- function(pats, rich_prob) {
  map_dfr(seq_len(nrow(pats)), function(i) {
    n_occ <- sample(1:3, 1, prob = c(0.5, 0.3, 0.2))
    map_dfr(seq_len(n_occ), function(o) simulate_occ(pats[i, ], o, rich = runif(1) < rich_prob))
  })
}

indiv_store <- list()
dev_p  <- make_patients(1:70, 0.8)
test_p <- make_patients(1001:1035, 0.8)
dev    <- simulate_set(dev_p, 0.85)
# Individual parameters of the development occasions, in the format of the Monolix output
# (used by the development schedule-screening script only)
ind <- as_tibble(do.call(rbind, indiv_store))
names(ind) <- c("id", "occ", paste0(sp$p8_names, "_mode"))
dir.create(file.path(out, "S12_omB060_monoErr", "IndividualParameters"))
readr::write_csv(ind, file.path(out, "S12_omB060_monoErr", "IndividualParameters", "estimatedIndividualParameters.txt"))
test   <- simulate_set(test_p, 0.85)
flat   <- map_dfr(1:4, function(i) simulate_occ(make_patients(2000 + i, 0.5), 1, rich = TRUE, flat = TRUE))

rich_keys <- test %>% filter(MDV == "0") %>% group_by(ID, OCC) %>%
  summarise(n = n(), tl = max(TIME), .groups = "drop") %>% filter(n >= 6, tl >= 6)
readr::write_csv(dev, file.path(out, "pre_work_train.csv"), na = ".")
readr::write_csv(test, file.path(out, "pre_work_test.csv"), na = ".")
readr::write_csv(test %>% semi_join(rich_keys, by = c("ID", "OCC")), file.path(out, "pre_work_test_n_sup_6.csv"), na = ".")
readr::write_csv(bind_rows(dev, test, flat), file.path(out, "Myfortic_merged_synthetic.csv"), na = ".")

# --- Small simulated ML training pool (replaces the 6,000-profile pool) ---
t_grid <- c(0, 0.3, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
mk_pool <- function(model, n, cl_mult) {
  pm <- exp(matrix(rep(sp$log_pop, each = n), n) + cbind(rnorm(n, log(cl_mult), 0.4), matrix(0, n, 7)))
  amt <- sample(c(180, 360, 540, 720, 1080), n, TRUE, c(0.12, 0.39, 0.19, 0.25, 0.05))
  C <- sapply(t_grid, function(tj) cc_s12_exact_mat(tj, pm, amt, 20, 12))
  colnames(C) <- paste0("C", t_grid)
  bind_cols(tibble(sim_id = paste0(model, "_", sprintf("%04d", 1:n)), source_model = model,
                   AMT = amt, AUC_ref = amt / pm[, 1]), as_tibble(C))
}
pool <- bind_rows(mk_pool("Winter_2008", 150, 1.1), mk_pool("Chen_2018", 150, 0.9),
                  mk_pool("Fromage_2024", 150, 1.0), mk_pool("S12_2026", 150, 1.0))
cc <- grep("^C[0-9]", names(pool), value = TRUE)
noisy <- pool
for (k in cc) { v <- noisy[[k]] * exp(rnorm(nrow(noisy), 0, 0.10)); noisy[[k]] <- ifelse(v < 0.5, 0.25, v) }
dir.create(file.path(out, "simulations"))
saveRDS(pool,  file.path(out, "simulations", "S1_sim_exact_noiseless.rds"))
saveRDS(noisy, file.path(out, "simulations", "S1_sim_exact_noisy10_LOQ.rds"))
message("Synthetic data written to ", out)
