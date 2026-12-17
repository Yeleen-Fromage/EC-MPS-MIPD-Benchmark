# =============================================================================
# Generic input/output helpers
# Source: Benchmarking_Four_Model-Informed_Precision_Dosing.Rmd (core-utilities, lines 111-139)
# Function bodies are copied verbatim from the analysis notebook that produced
# the published results; only file paths and file-writing calls were adapted.
# =============================================================================

read_delim_auto <- function(filepath) {
  lines5 <- readLines(filepath, n = 5, warn = FALSE)
  seps   <- c(";", ",", "\t")
  sep    <- seps[which.max(stringr::str_count(lines5[1], stringr::fixed(seps)))]
  df_out <- readr::read_delim(
    filepath, delim = sep, col_types = readr::cols(.default = "c"),
    trim_ws = TRUE, show_col_types = FALSE
  )
  names(df_out) <- sub("^\ufeff", "", gsub("\\s+", "", names(df_out)))
  df_out
}

num_safe <- function(x) {
  if (is.numeric(x)) x else suppressWarnings(as.numeric(stringr::str_replace(as.character(x), ",", ".")))
}

find_col <- function(col_names, candidates) {
  idx <- match(tolower(candidates), tolower(col_names))
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) NA_character_ else col_names[idx[1]]
}

parse_lss_times <- function(lss_str) {
  as.numeric(strsplit(sub("h$", "", lss_str), "-")[[1]])
}

# Console display (the notebook used knitr::kable; display only, no effect on results)
show_table <- function(df, caption_txt = NULL) {
  print_block(df, if (is.null(caption_txt)) "" else caption_txt)
}

# -----------------------------------------------------------------------------
# Helpers used under these names in the development notebooks (verbatim copies)
# Source: myfo_nov_26_nouveau_modele.Rmd and ML_MYFO_NOV_26.Rmd
# -----------------------------------------------------------------------------
lire_mlx <- function(fichier) {
  lignes <- readLines(fichier, n = 5, warn = FALSE)
  seps   <- c(",", ";", "\t")
  sep    <- seps[which.max(str_count(lignes[1], fixed(seps)))]
  df_out <- read_delim(fichier, delim = sep, col_types = cols(.default = "c"),
                       trim_ws = TRUE, show_col_types = FALSE)
  names(df_out) <- sub("^﻿", "", gsub("\\s+", "", names(df_out)))
  df_out
}

trouver_col <- function(noms, candidats) {
  idx <- match(tolower(candidats), tolower(noms))
  idx <- idx[!is.na(idx)]
  if (length(idx) == 0) NA_character_ else noms[idx[1]]
}

afficher_bloc <- function(df, titre) print_block(df, titre)
