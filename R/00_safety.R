# =============================================================================
# Output safety layer
# -----------------------------------------------------------------------------
# Every file written by the pipeline goes through the functions below. They
# guarantee that:
#   (1) nothing is written outside the current run folder (RUN_DIR);
#   (2) no existing file is ever overwritten;
#   (3) the run folder cannot be located inside an input folder.
# =============================================================================

norm_path <- function(p) {
  p <- gsub("\\", "/", p, fixed = TRUE)
  if (!grepl("^(/|[A-Za-z]:)", p)) p <- file.path(getwd(), p)
  # resolve the deepest existing ancestor, then re-append the non-existing remainder
  rest <- character(0); q <- p
  while (!file.exists(q) && dirname(q) != q) { rest <- c(basename(q), rest); q <- dirname(q) }
  q <- normalizePath(q, winslash = "/", mustWork = FALSE)
  for (r in rest) q <- if (r == "..") dirname(q) else if (r == ".") q else file.path(q, r)
  if (.Platform$OS.type == "windows") q <- tolower(q)
  sub("/+$", "", q)
}

path_is_inside <- function(child, parent) {
  c0 <- norm_path(child); p0 <- norm_path(parent)
  identical(c0, p0) || startsWith(c0, paste0(p0, "/"))
}

check_out_root <- function(out_root, protected_dirs) {
  for (pd in protected_dirs[!is.na(protected_dirs) & nzchar(protected_dirs)]) {
    if (path_is_inside(out_root, pd)) {
      stop("OUT_ROOT (", out_root, ") is inside an input folder (", pd, "). ",
           "Choose an output folder outside your data and previous results.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

create_run_dir <- function(out_root, resume_dir = NULL) {
  if (!is.null(resume_dir)) {
    if (!dir.exists(resume_dir)) stop("RESUME_RUN_DIR does not exist: ", resume_dir, call. = FALSE)
    if (!path_is_inside(resume_dir, out_root)) stop("RESUME_RUN_DIR must be inside OUT_ROOT.", call. = FALSE)
    return(norm_path(resume_dir))
  }
  dir.create(out_root, showWarnings = FALSE, recursive = TRUE)
  run_dir <- file.path(out_root, paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
  if (dir.exists(run_dir)) stop("Run folder already exists: ", run_dir, call. = FALSE)
  dir.create(run_dir, recursive = FALSE)
  norm_path(run_dir)
}

assert_writable <- function(path) {
  if (!exists("RUN_DIR", envir = .GlobalEnv)) stop("RUN_DIR is not defined: source analysis/00_setup.R first.", call. = FALSE)
  if (!path_is_inside(path, get("RUN_DIR", envir = .GlobalEnv))) {
    stop("Refused to write outside the run folder: ", path, call. = FALSE)
  }
  if (file.exists(path)) {
    # Only possible when an interrupted run is resumed (RESUME_RUN_DIR): the existing
    # file is kept and the new version receives a suffix.
    ext <- tools::file_ext(path); base <- sub(paste0("\\.", ext, "$"), "", path); k <- 2L
    repeat { cand <- paste0(base, "_attempt", k, if (nzchar(ext)) paste0(".", ext) else ""); if (!file.exists(cand)) break; k <- k + 1L }
    warning("File already exists in this run folder; kept unchanged. New version written to: ", cand, call. = FALSE)
    path <- cand
  }
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  path
}

# --- Safe writers ------------------------------------------------------------
write_csv_safe <- function(x, file, ...) {
  file <- assert_writable(file)
  readr::write_csv(x, file, ...)
  invisible(x)
}

saveRDS_safe <- function(object, file, ...) {
  file <- assert_writable(file)
  saveRDS(object, file, ...)
  invisible(file)
}

ggsave_safe <- function(filename, plot, ...) {
  filename <- assert_writable(filename)
  ggplot2::ggsave(filename = filename, plot = plot, ...)
  invisible(filename)
}

writeLines_safe <- function(text, con) {
  con <- assert_writable(con)
  writeLines(text, con)
  invisible(con)
}

# Development scripts are ports of the original notebooks: inside them, the
# usual names are masked by the safe versions so that no call can escape.
write_csv  <- function(x, file, ...) write_csv_safe(x, file, ...)
ggsave     <- function(filename, plot = ggplot2::last_plot(), ...) ggsave_safe(filename, plot, ...)

# --- Inter-script objects ------------------------------------------------------
obj_path <- function(name) file.path(RUN_DIR, "objects", paste0(name, ".rds"))

save_obj <- function(..., list_names = NULL) {
  nms <- c(as.character(substitute(list(...)))[-1], list_names)
  for (nm in nms) saveRDS_safe(get(nm, envir = parent.frame()), obj_path(nm))
  invisible(nms)
}

load_obj <- function(..., envir = .GlobalEnv) {
  for (nm in c(...)) {
    if (exists(nm, envir = envir, inherits = FALSE)) next
    f <- obj_path(nm)
    att <- list.files(dirname(f), pattern = paste0("^", nm, "_attempt[0-9]+\\.rds$"), full.names = TRUE)
    if (length(att)) f <- att[order(as.integer(sub(".*_attempt([0-9]+)\\.rds$", "\\1", att)), decreasing = TRUE)][1]
    if (!file.exists(f)) stop("Object '", nm, "' not found. Run the script that creates it first (see run_all.R).", call. = FALSE)
    assign(nm, readRDS(f), envir = envir)
  }
  invisible(TRUE)
}

has_obj <- function(name) exists(name, envir = .GlobalEnv, inherits = FALSE) || file.exists(obj_path(name))

# --- Console log of each script --------------------------------------------------
# When a script runs as a separate R process launched by run_all.R (MIPD_CHILD = 1),
# its whole console output is already captured in logs/<script>.log by run_all.R.
# When a script is sourced by hand, its printed output is copied to logs/<script>.log.
is_child <- function() identical(Sys.getenv("MIPD_CHILD"), "1")

start_log <- function(script_name) {
  message("== ", script_name, " started ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ==")
  if (is_child()) return(invisible(NULL))
  f <- file.path(RUN_DIR, "logs", paste0(script_name, "_interactive.log"))
  k <- 1L
  while (file.exists(f)) { k <- k + 1L; f <- file.path(RUN_DIR, "logs", paste0(script_name, "_interactive_attempt", k, ".log")) }
  f <- assert_writable(f)
  con <- file(f, open = "wt")
  sink(con, split = TRUE)
  invisible(con)
}

stop_log <- function(con) {
  message("== finished ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ==")
  if (!is.null(con)) {
    if (sink.number() > 0) sink()
    try(close(con), silent = TRUE)
  }
  invisible(TRUE)
}

print_block <- function(df, title) {
  old <- options(width = 250); on.exit(options(old))
  cat("\n============================================================\n")
  cat(title, "\n")
  cat("============================================================\n")
  print(as.data.frame(df), row.names = FALSE)
}
