# =============================================================================
# 10_hybrid_final - Hybrid residual correction: final models (training -> held-out)
# -----------------------------------------------------------------------------
# Fits the pre-specified glmnet corrections (LASSO alpha = 1 on 0-2-4-6-8 h;
# elastic net alpha = 0.5 on 0-2-4-8 h; alphas fixed in development) and applies them once.
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (section 5, lines 1559-1569).
# Computations are copied verbatim; only paths and file writing were adapted.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("10_hybrid_final")
load_obj("res_u_tr5", "res_u_tr4", "res_u_5pt", "res_u_4pt", "ex_tr_5pt", "ex_tr_4pt", "ex_te_5pt", "ex_te_4pt")

hyb_5pt <- fit_hyb_destere(res_u_tr5, ex_tr_5pt$OC, res_u_5pt, ex_te_5pt$OC, c(0, 2, 4, 6, 8), alpha_fix = 1.0, "0-2-4-6-8h")
hyb_4pt <- fit_hyb_destere(res_u_tr4, ex_tr_4pt$OC, res_u_4pt, ex_te_4pt$OC, c(0, 2, 4, 8),    alpha_fix = 0.5, "0-2-4-8h")

tab_hyb_audit <- bind_rows(hyb_5pt$audit, hyb_4pt$audit)
tab_hyb_coefs <- bind_rows(hyb_5pt$coef_min, hyb_5pt$coef_1se, hyb_4pt$coef_min, hyb_4pt$coef_1se)
tab_hyb_stab  <- bind_rows(hyb_5pt$stab %>% slice_head(n = 15), hyb_4pt$stab %>% slice_head(n = 15))

write_csv_safe(tab_hyb_audit, file.path(DIR_TABLES, "TableS8_Hybrid_Corrections_and_Clipping.csv"))
write_csv_safe(tab_hyb_coefs, file.path(DIR_TABLES, "TableS9_Hybrid_Deployable_Coefficients_TRIPOD.csv"))
write_csv_safe(tab_hyb_stab,  file.path(DIR_TABLES, "TableS10_Hybrid_Bootstrap_Stability_Top15.csv"))
show_table(tab_hyb_audit, "Supplementary Table S8. Hybrid Destere Log-Correction Distribution and Clipping Audit")

save_obj(hyb_5pt, hyb_4pt)

stop_log(log_con)
