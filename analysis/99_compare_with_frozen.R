# =============================================================================
# 99_compare_with_frozen - Compare this run with previously saved results
# -----------------------------------------------------------------------------
# Reads (never writes) the tables of a previous run of the original notebooks
# (DIR_FROZEN_RESULTS/tables, and DIR_FROZEN_RESULTS/audit_round4 for R-08) and
# compares them cell by cell with the tables of the current run.
# Output: comparison_with_frozen.csv in the current run folder.
# Expected: IDENTICAL for every table that exists in both runs.
# =============================================================================
source("analysis/00_setup.R")
log_con <- start_log("99_compare_with_frozen")

read_chr <- function(f) {
  utils::read.csv(f, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"),
                  stringsAsFactors = FALSE, encoding = "UTF-8")
}

compare_tables <- function(f_new, f_old, tol = 1e-6) {
  a <- read_chr(f_new); b <- read_chr(f_old)
  if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) {
    return(data.frame(Status = "STRUCTURE_DIFFERS", n_cells = NA, n_diff = NA, max_abs_numeric_diff = NA,
                      detail = sprintf("new %dx%d vs previous %dx%d", nrow(a), ncol(a), nrow(b), ncol(b))))
  }
  n_diff <- 0L; max_d <- 0
  for (j in seq_along(a)) {
    va <- a[[j]]; vb <- b[[j]]
    na <- suppressWarnings(as.numeric(va)); nb <- suppressWarnings(as.numeric(vb))
    num <- !is.na(na) & !is.na(nb)
    if (any(num)) {
      d <- abs(na[num] - nb[num]); max_d <- max(max_d, d); n_diff <- n_diff + sum(d > tol)
    }
    oth <- !num
    same_txt <- (is.na(va[oth]) & is.na(vb[oth])) | (!is.na(va[oth]) & !is.na(vb[oth]) & va[oth] == vb[oth])
    n_diff <- n_diff + sum(!same_txt)
  }
  data.frame(Status = if (n_diff == 0) "IDENTICAL" else "DIFFERENT", n_cells = nrow(a) * ncol(a),
             n_diff = n_diff, max_abs_numeric_diff = max_d, detail = "")
}

# Latest version of each table of this run (a resumed run may hold "_attemptN" copies)
new_files <- list.files(DIR_TABLES, pattern = "\\.csv$", full.names = TRUE)
base_name <- sub("_attempt[0-9]+\\.csv$", ".csv", basename(new_files))
attempt   <- suppressWarnings(as.integer(sub(".*_attempt([0-9]+)\\.csv$", "\\1", basename(new_files))))
attempt[is.na(attempt)] <- 1L
latest <- tapply(seq_along(new_files), base_name, function(ix) new_files[ix][which.max(attempt[ix])])

old_dirs <- c(file.path(DIR_FROZEN_RESULTS, "tables"))
map_r08  <- c("Table4_Paired_TOST_FB_Median.csv" = "audit_round4/R08_TOST_FBmediane.csv",
              "Table4b_TOST_Margin_Sensitivity.csv" = "audit_round4/R08_TOST_marges.csv")

rows <- list()
for (nm in names(latest)) {
  f_old <- if (nm %in% names(map_r08)) file.path(DIR_FROZEN_RESULTS, map_r08[[nm]]) else file.path(old_dirs, nm)
  if (!file.exists(f_old)) {
    rows[[nm]] <- data.frame(Table = nm, Status = "NO_PREVIOUS_VERSION", n_cells = NA, n_diff = NA,
                             max_abs_numeric_diff = NA, detail = "")
    next
  }
  cat("Comparing", nm, "...\n")
  res <- tryCatch(compare_tables(latest[[nm]], f_old),
                  error = function(e) data.frame(Status = "READ_ERROR", n_cells = NA, n_diff = NA,
                                                 max_abs_numeric_diff = NA, detail = conditionMessage(e)))
  rows[[nm]] <- cbind(data.frame(Table = nm), res)
}
cmp <- do.call(rbind, rows); rownames(cmp) <- NULL

write_csv_safe(cmp, file.path(RUN_DIR, "comparison_with_frozen.csv"))
print(cmp, row.names = FALSE)
message(sprintf("Comparison: %d identical, %d different, %d without previous version, %d other.",
                sum(cmp$Status == "IDENTICAL"), sum(cmp$Status == "DIFFERENT"),
                sum(cmp$Status == "NO_PREVIOUS_VERSION"),
                sum(!cmp$Status %in% c("IDENTICAL", "DIFFERENT", "NO_PREVIOUS_VERSION"))))
stop_log(log_con)
