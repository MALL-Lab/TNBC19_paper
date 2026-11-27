#!/usr/bin/env Rscript
# ==============================================================================
# Forest plot of benchmark C-indices across validation cohorts
#
# Primary method per signature:
#   - Signatures with published coefficients (TNBC_19, Chen2022_6gene):
#       use Coefs (external scaling, gene-only)
#   - Signatures with a published scoring algorithm but no coefficients
#       (Conte2024_IGG): use Published (that algorithm, published direction)
#   - Other signatures: use PC1 (external scaling)
#       Rationale: PC1 maximizes explained variance of the gene set without
#       assuming a signed direction of effect. MeanZ assumes equal weight and
#       identical direction across all genes, which is not valid for
#       bidirectional signatures (e.g., tumor-suppressor + oncogene mixes).
#   - MeanZ row is reported in the supplementary tables only.
#
# Also produces a companion plot of HR per 1-SD across cohorts (if
# hr_per_sd.tsv is present).
#
# Outputs:
#   figures/Figure_benchmark_forest.png      (C-index forest, the fallback
#                                             of Figure 1B in figures_main.R)
#   figures/FigureS_hr_per_sd_forest.png     (HR per 1-SD across cohorts)
# ==============================================================================

library(ggplot2)
library(dplyr, warn.conflicts = FALSE)
library(patchwork)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")

# SIGNATURE_LABELS / sig_label(): never print a raw internal signature key.
source(file.path(PROJECT_ROOT, "scripts",
                 "signatures.R"))

OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_PURPLE <- "#CC79A7"
OI_GREY   <- "#999999"
OI_BLACK  <- "#000000"

# Presentation labels for the internal cohort keys (plots only, the data and
# the written TSV keep the internal keys).
COHORT_LABELS <- c("SCAN-B_train" = "SCAN-B training",
                   "SCAN-B_test"  = "SCAN-B test",
                   "TCGA"         = "TCGA",
                   "METABRIC"     = "METABRIC")
cohort_label <- function(x) unname(COHORT_LABELS[as.character(x)])

theme_forest <- function(base_size = 10) {
  theme_minimal(base_size = base_size) %+replace%
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(color = "#EEEEEE"),
          axis.text.y = element_text(color = "#333333",
                                     size = rel(0.9)),
          axis.title = element_text(face = "bold", size = rel(0.95)),
          legend.position = "top", legend.title = element_blank(),
          strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold", hjust = 0,
                                    size = rel(1.1)))
}

# --- Load benchmark ---------------------------------------------------------

bench <- read.table(file.path(RESULTS_DIR, "benchmark_fair.tsv"),
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# --- Primary method selection ------------------------------------------------
# For each (Cohort, Signature) pair, pick ONE row by this fixed rule:
#   - If Scaling=="external" & Method=="Coefs" available -> use it
#   - Else if Method=="Published" available -> use it
#   - Else: use PC1 (external)
#   - Never MeanZ in the primary panel

primary <- bench |>
  filter(Scaling == "external") |>
  group_by(Cohort, Signature) |>
  arrange(factor(Method, levels = c("Coefs", "Published", "PC1", "MeanZ"))) |>
  slice_head(n = 1) |>
  ungroup() |>
  # Keep the internal key in `Signature` so the written TSV stays joinable
  # with the other results files. `Label` is presentation only.
  mutate(Label     = factor(sig_label(Signature),
                            levels = rev(sig_label(
                                         c("TNBC_19", "Chen2022_6gene",
                                           "Conte2024_IGG",
                                           "PAM50", "OncotypeDX",
                                           "Wu2022_ferroptosis",
                                           "Pu2022_necroptosis",
                                           "Zhu2022_cuproptosis",
                                           "Zhang2023_EMT",
                                           "Xu2023_stemness",
                                           "Song2024_immune",
                                           "Sato2024_immuneRec",
                                           "Yang_3", "Keenan_2")))),
         Cohort    = factor(Cohort,
                            levels = c("SCAN-B_test", "TCGA", "METABRIC")),
         Fairness  = ifelse(Fair, "Fair", "Train-overlap")) |>
  filter(!is.na(C))

# --- Forest of C-index per cohort -------------------------------------------

fig_forest <- ggplot(primary, aes(x = C, y = Label,
                                  color = Fairness, shape = Method)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = OI_GREY) +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_up), height = 0.25,
                 linewidth = 0.4) +
  geom_point(size = 2.4) +
  facet_wrap(~ Cohort, nrow = 1,
             labeller = as_labeller(cohort_label)) +
  scale_x_continuous(limits = c(0.3, 0.95),
                     breaks = c(0.5, 0.6, 0.7, 0.8, 0.9)) +
  scale_color_manual(values = c("Fair" = OI_BLUE,
                                "Train-overlap" = OI_ORANGE),
                     labels = c("Fair" = "Independent",
                                "Train-overlap" = "Trained on this cohort")) +
  scale_shape_manual(values = c("Coefs" = 16, "Published" = 18, "PC1" = 17,
                                "MeanZ" = 15)) +
  labs(x = "Harrell's C-index (95% CI)", y = NULL,
       title = "Benchmark of TNBC-19 vs published TNBC and breast-cancer signatures",
       subtitle = paste0("Primary method: Coefs (published coefficients) or ",
                         "Published (published scoring algorithm), else PC1 ",
                         "(external scaling).",
                         "\nOrange: signature trained partially or fully on the ",
                         "evaluation cohort (interpret with caution)")) +
  theme_forest()

ggsave(file.path(FIGURES_DIR, "Figure_benchmark_forest.png"),
       fig_forest, width = 11, height = 6, dpi = 300)
cat(sprintf("  Saved: %s\n",
            file.path(FIGURES_DIR, "Figure_benchmark_forest.png")))

# --- Companion: HR per 1-SD forest plot ------------------------------------

if (file.exists(file.path(RESULTS_DIR, "hr_per_sd.tsv"))) {
  hr <- read.table(file.path(RESULTS_DIR, "hr_per_sd.tsv"),
                   header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  hr$Cohort <- factor(hr$Cohort,
                      levels = c("SCAN-B_train", "SCAN-B_test",
                                 "TCGA", "METABRIC"))
  # Printed at 0.7 of the text width (about 11 cm), so the canvas is kept
  # close to that size to hold the text at print size.
  fig_hr <- ggplot(hr, aes(x = HR_per_SD, y = Cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = OI_GREY) +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.25,
                   linewidth = 0.5, color = OI_BLUE) +
    geom_point(size = 2.4, color = OI_BLUE) +
    scale_x_log10(breaks = c(0.5, 1, 1.5, 2, 3, 5)) +
    scale_y_discrete(limits = rev(levels(hr$Cohort)),
                     labels = cohort_label) +
    labs(x = "Hazard ratio per 1-SD of risk score (log scale)", y = NULL,
         title = "TNBC-19 continuous HR per 1-SD across cohorts",
         subtitle = "Dashed line at HR = 1 (no effect)") +
    theme_forest(base_size = 9) +
    theme(axis.text.y = element_text(color = "#333333", size = rel(1),
                                     hjust = 1),
          axis.text.x = element_text(size = rel(0.9)),
          plot.subtitle = element_text(size = rel(0.9), hjust = 0,
                                       color = "#444444",
                                       margin = margin(b = 4)))
  ggsave(file.path(FIGURES_DIR, "FigureS_hr_per_sd_forest.png"),
         fig_hr, width = 4.6, height = 2.8, dpi = 300)
  cat(sprintf("  Saved: %s\n",
              file.path(FIGURES_DIR, "FigureS_hr_per_sd_forest.png")))
}

# --- Save primary-method TSV for paper ------------------------------------

write.table(primary[, c("Cohort", "Signature", "Trained_on", "Fair",
                        "Method", "N_available", "N_total",
                        "C", "CI_lo", "CI_up", "p",
                        "CI_lo_unrounded", "CI_up_unrounded")],
            file.path(RESULTS_DIR, "benchmark_primary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
