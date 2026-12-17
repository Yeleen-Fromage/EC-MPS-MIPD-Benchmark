# =============================================================================
# 02_dev_s12_estimation_monolix - Estimation of the final population model S12
# -----------------------------------------------------------------------------
# Writes the analytical structural model (two gamma inputs, two compartments,
# periodic steady state, CL/F parameterisation) and re-estimates S12 with
# Monolix (SAEM), omega_beta fixed at 0.60, IIV on CL/F, beta, u_t1, u_f1, db2,
# IOV on CL/F, u_t1, u_f1, covariates on CL/F (early post-transplant period,
# indication, sex, cyclosporine), log-normal (constant on log scale) residual error,
# M3 for censored data (CENS/LIMIT columns).
# NOTE: the structural model file uses an approximate periodic tail (two explicit
# previous doses + geometric tail); the evaluation engine (R/s12_engine.R) sums five
# previous doses exactly before the tail. See README, "Known deviations".
# Requires Monolix and the R package lixoftConnectors.
# Source: myfo_nov_26_nouveau_modele.Rmd, chunks "ETAPE 4" (ecrire_sup_mono) and
# "ESTIMATION MONOLIX DE S12_omB060_monoErr" (verbatim, paths adapted).
# =============================================================================
source("analysis/00_setup.R")
if (!isTRUE(RUN_DEV_MONOLIX_S12)) {
  message("RUN_DEV_MONOLIX_S12 = FALSE in config/config.R: 02_dev_s12_estimation_monolix skipped.")
} else {
  if (!requireNamespace("lixoftConnectors", quietly = TRUE)) stop("Package lixoftConnectors (Monolix) required.")
  log_con <- start_log("02_dev_s12_estimation_monolix")
  tryCatch(local({
library(lixoftConnectors)
initializeLixoftConnectors(software = "monolix", force = TRUE)
dir_out <- file.path(DIR_DEV, "monolix")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

# Dataset: the frozen v4 file (or the regenerated one if USE_FROZEN_ARTEFACTS = FALSE)
f_data_v4_mono <- if (isTRUE(USE_FROZEN_ARTEFACTS)) F_TRAIN_V4 else file.path(DIR_DEV, "data_preparation", "pre_work_train_v4_mono.csv")

ecrire_sup_mono <- function(fichier, db1_fix = 20, dual_out = FALSE) {
  out_blk <- if (dual_out) {
    c("Cc_hplc = Cc", "Cc_immuno = Cc", "OUTPUT:", "output = {Cc_hplc, Cc_immuno}")
  } else {
    c("OUTPUT:", "output = {Cc}")
  }
  writeLines_safe(c(
    "[LONGITUDINAL]",
    "input={CL_F,beta,d_alpha,u_fa,u_f1,u_t1,sh2,db2}",
    "EQUATION:",
    "if (t > tDose)",
    "   dt = t - tDose",
    "else",
    "   dt = 0",
    "end",
    "tau = 12",
    sprintf("db1 = %.4f", db1_fix),
    "alpha = beta + d_alpha",
    "f_alpha = u_fa / (1 + u_fa)",
    "f1 = u_f1 / (1 + u_f1)",
    "t_pic1 = 0.25 + 7.25 * (u_t1 / (1 + u_t1))",
    "rt1 = alpha + db1",
    "sh1 = rt1 * t_pic1",
    "rt2 = alpha + db2",
    "db1_b = d_alpha + db1",
    "db2_b = d_alpha + db2",
    "coef1 = (f_alpha * alpha) / CL_F",
    "coef2 = ((1 - f_alpha) * beta) / CL_F",
    "lg1_a = sh1 * log(rt1 / db1)",
    "lg1_b = sh1 * log(rt1 / db1_b)",
    "lg2_a = sh2 * log(rt2 / db2)",
    "lg2_b = sh2 * log(rt2 / db2_b)",
    "if (dt > 0)",
    "   p1a_0 = gamcdf(db1 * dt, sh1)   * exp(min(lg1_a - alpha * dt, 500))",
    "   p1b_0 = gamcdf(db1_b * dt, sh1) * exp(min(lg1_b - beta * dt,  500))",
    "   p2a_0 = gamcdf(db2 * dt, sh2)   * exp(min(lg2_a - alpha * dt, 500))",
    "   p2b_0 = gamcdf(db2_b * dt, sh2) * exp(min(lg2_b - beta * dt,  500))",
    "   c_cur = amtDose * (f1 * (coef1 * p1a_0 + coef2 * p1b_0) + (1 - f1) * (coef1 * p2a_0 + coef2 * p2b_0))",
    "else",
    "   c_cur = 0",
    "end",
    "s1 = dt + tau",
    "s2 = dt + 2 * tau",
    "den_a = max(1 - exp(-alpha * tau), 1e-6)",
    "den_b = max(1 - exp(-beta * tau),  1e-6)",
    "p1a_1 = gamcdf(db1 * s1, sh1)   * exp(min(lg1_a - alpha * s1, 500))",
    "p1b_1 = gamcdf(db1_b * s1, sh1) * exp(min(lg1_b - beta * s1,  500))",
    "p2a_1 = gamcdf(db2 * s1, sh2)   * exp(min(lg2_a - alpha * s1, 500))",
    "p2b_1 = gamcdf(db2_b * s1, sh2) * exp(min(lg2_b - beta * s1,  500))",
    "p1a_t = exp(min(lg1_a - alpha * s2, 500)) / den_a",
    "p1b_t = exp(min(lg1_b - beta * s2,  500)) / den_b",
    "p2a_t = exp(min(lg2_a - alpha * s2, 500)) / den_a",
    "p2b_t = exp(min(lg2_b - beta * s2,  500)) / den_b",
    "c_prev = amtDose * (f1 * (coef1 * (p1a_1 + p1a_t) + coef2 * (p1b_1 + p1b_t)) + (1 - f1) * (coef1 * (p2a_1 + p2a_t) + coef2 * (p2b_1 + p2b_t)))",
    "Cc = max(c_cur + c_prev, 1e-6)",
    out_blk
  ), con = fichier)
  fichier
}

f_mono <- ecrire_sup_mono(file.path(dir_out, "Sup_db20_mono.txt"), db1_fix = 20, dual_out = FALSE)

nom_s12 <- "S12_omB060_monoErr"
dir_s12 <- file.path(dir_out, nom_s12)   # [ported: path adapted]
f_mlx12 <- file.path(dir_out, paste0(nom_s12, ".mlxtran"))   # [ported: path adapted]

ht_v4_mono <- c("id","occ","time","observation","mdv","cens","limit","amount",
                "contcov","catcov","catcov","catcov","catcov")

init_s12 <- c(CL_F_pop = 8.0, beta_pop = 0.075, d_alpha_pop = 1.85,
              u_fa_pop = 0.60, u_f1_pop = 3.00, u_t1_pop = 0.55,
              sh2_pop = 46.5, db2_pop = 2.00)

message(sprintf("\n================ RUN S12 : %s [%s] ================",
                nom_s12, format(Sys.time(), "%H:%M:%S")))

if (!(FALSE &&   # [ported: always estimate in a new folder]
      file.exists(file.path(dir_s12, "IndividualParameters", "estimatedIndividualParameters.txt")))) {
  newProject(
    data = list(dataFile = f_data_v4_mono, headerTypes = ht_v4_mono,
                observationTypes = list(DV = "continuous")),
    modelFile = f_mono
  )

  p_noms <- names(getIndividualParameterModel()$distribution)
  do.call(setIndividualParameterDistribution, setNames(as.list(rep("logNormal", length(p_noms))), p_noms))

  v_curr <- getIndividualParameterModel()$variability
  v_id   <- setNames(rep(FALSE, length(v_curr$id)),  names(v_curr$id))
  v_occ  <- setNames(rep(FALSE, length(v_curr$OCC)), names(v_curr$OCC))
  v_id[c("CL_F", "beta", "u_t1", "u_f1", "db2")] <- TRUE
  v_occ[c("CL_F", "u_t1", "u_f1")] <- TRUE
  setIndividualParameterVariability(list(id = v_id, OCC = v_occ))

  setCovariateModel(
    CL_F = c(PG_early_clean = TRUE, IND_clean = TRUE, SEX_0 = TRUE, COT_ciclo = TRUE)
  )

  obs_noms <- names(getContinuousObservationModel()$errorModel)
  do.call(setErrorModel, setNames(as.list(rep("constant", length(obs_noms))), obs_noms))
  do.call(setObservationDistribution, setNames(as.list(rep("logNormal", length(obs_noms))), obs_noms))

  pop_info <- getPopulationParameterInformation()
  for (pn in intersect(names(init_s12), pop_info$name)) {
    pop_info$initialValue[pop_info$name == pn] <- init_s12[[pn]]
  }
  pop_info$initialValue[pop_info$name == "omega_beta"] <- 0.60
  pop_info$method[pop_info$name == "omega_beta"]       <- "FIXED"
  setPopulationParameterInformation(pop_info)

  setProjectSettings(directory = dir_s12)
  saveProject(projectFile = f_mlx12)

  sc <- getScenario()
  sc$tasks["populationParameterEstimation"]   <- TRUE
  sc$tasks["conditionalDistributionSampling"] <- TRUE
  sc$tasks["conditionalModeEstimation"]       <- TRUE
  sc$tasks["standardErrorEstimation"]         <- FALSE
  sc$tasks["logLikelihoodEstimation"]         <- FALSE
  sc$tasks["plots"]                           <- FALSE
  setScenario(sc)
  runScenario()

  tryCatch({
    runStandardErrorEstimation(linearization = TRUE)
    se_l <- getEstimatedStandardErrors()
    if (!is.null(se_l$linearization)) {
      pop_e <- getEstimatedPopulationParameters()
      tab_f <- tibble(Parametre = names(pop_e), Valeur = as.numeric(pop_e)) %>%
        left_join(se_l$linearization %>% transmute(Parametre = parameter, SE = se, RSE_pct = rse), by = "Parametre")
      write_csv(tab_f, file.path(dir_s12, "fim_lin_resume.csv"))
    }
  }, error = function(e) warning("FIM lin : ", conditionMessage(e)))
}

f_fim12 <- file.path(dir_s12, "fim_lin_resume.csv")
if (file.exists(f_fim12)) {
  afficher_bloc(
    read_csv(f_fim12, show_col_types = FALSE) %>%
      mutate(Valeur = round(Valeur, 4), SE = round(SE, 4), RSE_pct = round(RSE_pct, 1)),
    "2. PARAMETRES ET FIM LINEARISATION : S12_omB060_monoErr"
  )
}

# ============================================================

# ---- Comparison with the frozen parameters ----
new_p <- lire_mlx(file.path(dir_s12, "populationParameters.txt"))
old_p <- lire_mlx(F_S12_POP)
cmp <- dplyr::full_join(
  tibble(Parameter = new_p[[1]], New = num_safe(new_p[[2]])),
  tibble(Parameter = old_p[[1]], Frozen = num_safe(old_p[[2]])), by = "Parameter") %>%
  dplyr::mutate(Rel_diff_pct = round(100 * (New - Frozen) / Frozen, 3))
afficher_bloc(cmp, "RE-ESTIMATED S12 vs FROZEN populationParameters.txt")
write_csv(cmp, file.path(dir_out, "check_S12_reestimated_vs_frozen.csv"))
cat("Monolix / lixoftConnectors version:\n"); print(tryCatch(lixoftConnectors::getLixoftConnectorsState(), error = function(e) conditionMessage(e)))
  }), finally = stop_log(log_con))
}
