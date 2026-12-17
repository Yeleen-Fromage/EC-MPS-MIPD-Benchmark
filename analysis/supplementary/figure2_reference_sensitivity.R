# =============================================================================
# Figure 2 - rRMSE of the main approaches under the primary reference (C0 closure)
# and under the alternative reference (terminal exponential tail, no C0 closure)
# Reads the tables of an existing run folder; writes a new file without
# overwriting anything.
# Usage: set the working directory to the repository root (or give RUN_DIR), then source this file.
# =============================================================================
library(ggplot2)

RUN_DIR <- NULL   # NULL = most recent outputs/run_* folder of this repository; or the full path of a run folder
if (is.null(RUN_DIR)) {
  runs <- sort(list.dirs("outputs", recursive = FALSE, full.names = TRUE))
  runs <- runs[grepl("^run_", basename(runs))]
  if (!length(runs)) stop("No run folder found in ", normalizePath("outputs", mustWork = FALSE),
                          ".
Set the working directory to the repository root (setwd) or give RUN_DIR explicitly.", call. = FALSE)
  RUN_DIR <- tail(runs, 1)
}
message("Run folder used: ", normalizePath(RUN_DIR, winslash = "/"))
if (!dir.exists(file.path(RUN_DIR, "tables")))
  stop("Run folder not found: ", RUN_DIR, "\nCheck RUN_DIR at the top of this script.", call. = FALSE)

latest <- function(dir, pattern) {
  f <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (!length(f)) stop("No file matching ", pattern, " in ", dir)
  f[which.max(file.mtime(f))]
}
tab_dir  <- file.path(RUN_DIR, "tables")
prim <- read.csv(latest(tab_dir, "^Table3_Master_Comparison_HoldOut_Primary.*\\.csv$"), check.names = FALSE)
noc0 <- read.csv(latest(tab_dir, "^TableS13_Master_Comparison_NoC0_ExpTail.*\\.csv$"), check.names = FALSE)

keep <- c("01_FullBayes_S12_Median"           = "Full Bayesian (PSS-2G)",
          "03_MAP_BE_S12"                     = "MAP-BE (PSS-2G)",
          "03b_Hybrid_Destere_lamMin_PreSpec" = "Hybrid (pre-specified)",
          "08_ML_Sim10_SVM_Primary"           = "Pure ML, SVM (simulations)",
          "09_ML_Sim10_XGB"                   = "Pure ML, XGBoost (simulations)",
          "14_ML_RealTrain806_SVM"            = "ML trained on real data (SVM)")

prep <- function(d, ref_label) {
  d <- d[d$Schedule %in% c("0-2-4-6-8h", "0-2-4-8h") & d$Method %in% names(keep), ]
  data.frame(Schedule = sub("h$", " h", d$Schedule),
             Approach = unname(keep[d$Method]),
             rRMSE    = d$rRMSE_pct,
             Reference = ref_label)
}
df <- rbind(prep(prim, "Primary reference (C0 closure at 12 h)"),
            prep(noc0, "Alternative reference (exponential tail, no C0 closure)"))
df$Approach  <- factor(df$Approach, levels = rev(unname(keep)))
df$Schedule  <- factor(df$Schedule, levels = c("0-2-4-6-8 h", "0-2-4-8 h"))
df$Reference <- factor(df$Reference, levels = rev(unique(df$Reference)))   # primary bar drawn on top

print(df[order(df$Schedule, df$Approach, df$Reference), ], row.names = FALSE)   # values used in the figure

p <- ggplot(df, aes(x = Approach, y = rRMSE, fill = Reference)) +
  geom_hline(yintercept = 20, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", rRMSE)), position = position_dodge(width = 0.75),
            hjust = -0.15, size = 3) +
  coord_flip(clip = "off") +
  facet_wrap(~ Schedule, ncol = 2) +
  scale_fill_manual(values = c("#9ECAE1", "#2171B5")) +
  guides(fill = guide_legend(reverse = TRUE)) +
  scale_y_continuous(limits = c(0, ceiling(max(df$rRMSE) * 1.15)), expand = c(0, 0)) +
  labs(x = NULL, y = "Relative root mean squared error (%)", fill = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        legend.position = "top", strip.text = element_text(face = "bold"),
        plot.background = element_rect(fill = "white", colour = NA))

print(p)

out_dir <- file.path(RUN_DIR, "figures")
dir.create(out_dir, showWarnings = FALSE)
base <- file.path(out_dir, "Figure2_Reference_Sensitivity")
k <- 1; stem <- base
while (file.exists(paste0(stem, ".png")) || file.exists(paste0(stem, ".pdf"))) { k <- k + 1; stem <- paste0(base, "_attempt", k) }
ggsave(paste0(stem, ".png"), p, width = 9, height = 4.8, dpi = 300, bg = "white")
ggsave(paste0(stem, ".pdf"), p, width = 9, height = 4.8, bg = "white")
message("Figure 2 written to: ", stem, ".png / .pdf")
