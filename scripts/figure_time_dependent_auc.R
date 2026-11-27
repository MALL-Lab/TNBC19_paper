#!/usr/bin/env Rscript
# ==============================================================================
# Overlay of time-dependent AUC(t) across validation cohorts
#
# Demonstrates visually the early prognostic window: if AUC(t) decreases from
# 3y to 10y, the signature concentrates its discrimination on early events,
# which is consistent with a hazard that wanes after the first relapse peak
# characteristic of TNBC.
#
# Input:
#   results/time_dependent_auc.tsv
#     columns: Cohort, Years, AUC, AUC_se
#     cohorts covered: SCAN-B_train, SCAN-B_test, TCGA, METABRIC
#     timepoints: 3y, 5y, 10y (TCGA lacks 10y: follow-up too short)
#
# Output:
#   figures/FigureS_time_dependent_auc.png   (8 x 5 inches, 300 dpi)
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr, warn.conflicts = FALSE)
})

log_step("figure_time_dependent_auc.R: start")

# --- Okabe-Ito palette (colour-blind safe) ---------------------------------
OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_PURPLE <- "#CC79A7"
OI_VERMIL <- "#D55E00"
OI_GREEN  <- "#009E73"
OI_GREY   <- "#666666"

COHORT_PAL <- c(
  "SCAN-B_train" = OI_BLUE,
  "SCAN-B_test"  = OI_ORANGE,
  "TCGA"         = OI_PURPLE,
  "METABRIC"     = OI_VERMIL
)

# --- Load AUC(t) table -----------------------------------------------------
tsv_path <- file.path(RESULTS_DIR, "time_dependent_auc.tsv")
if (!file.exists(tsv_path)) {
  stop(sprintf("Missing input: %s", tsv_path))
}

auc <- read.table(tsv_path, header = TRUE, sep = "\t",
                  stringsAsFactors = FALSE)

log_step(sprintf("Loaded %d rows from %s", nrow(auc), basename(tsv_path)))

# --- Reshape + CI ----------------------------------------------------------
# Snap the real-world timepoints (~2.998, ~4.997, ~9.993 years) to exact
# integer labels for clean axis ticks. The original continuous values are
# driven by the number of days / 365.25, so the anchoring is unambiguous.
auc <- auc |>
  mutate(
    Time_years = round(Years),
    AUC_lo     = pmax(0, AUC - 1.96 * AUC_se),
    AUC_hi     = pmin(1, AUC + 1.96 * AUC_se)
  )

expected_cohorts <- c("SCAN-B_train", "SCAN-B_test", "TCGA", "METABRIC")
expected_times   <- c(3, 5, 10)

missing <- expand.grid(Cohort = expected_cohorts,
                       Time_years = expected_times,
                       stringsAsFactors = FALSE) |>
  anti_join(auc, by = c("Cohort", "Time_years"))

if (nrow(missing) > 0) {
  cat("Note: the following cohort-timepoint combinations are absent ",
      "from the TSV and will be omitted from the plot:\n", sep = "")
  print(missing)
}

auc <- auc |>
  filter(Cohort %in% expected_cohorts,
         Time_years %in% expected_times) |>
  mutate(Cohort = factor(Cohort, levels = expected_cohorts))

# --- Plot ------------------------------------------------------------------
# Small horizontal jitter so error bars from overlapping cohorts at the
# same timepoint do not occlude each other.
dodge <- position_dodge(width = 0.4)

fig <- ggplot(auc, aes(x = Time_years, y = AUC,
                       color = Cohort, group = Cohort)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = OI_GREY) +
  geom_line(position = dodge, linewidth = 0.6, alpha = 0.9) +
  geom_errorbar(aes(ymin = AUC_lo, ymax = AUC_hi),
                width = 0.25, linewidth = 0.5, position = dodge) +
  geom_point(position = dodge, size = 2.8) +
  scale_x_continuous(breaks = expected_times,
                     labels = paste0(expected_times, "y"),
                     limits = c(2.3, 10.7)) +
  # coord_cartesian, not limits, so that an error bar extending past the
  # axis is clipped and not dropped
  scale_y_continuous(breaks = seq(0.3, 0.9, 0.1)) +
  coord_cartesian(ylim = c(0.3, 0.9)) +
  scale_color_manual(values = COHORT_PAL,
                     breaks = expected_cohorts,
                     labels = c("SCAN-B training", "SCAN-B test",
                                "TCGA", "METABRIC")) +
  labs(x = "Time horizon",
       y = "Time-dependent AUC (95% CI)",
       color = NULL,
       title = "Time-dependent AUC(t) of TNBC-19 across cohorts",
       subtitle = paste0("Dashed = AUC=0.5 (no discrimination). ",
                         "TCGA lacks 10y due to shorter follow-up.")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        legend.position = "top",
        plot.title = element_text(face = "bold", hjust = 0),
        plot.subtitle = element_text(color = "#555555",
                                     size = rel(0.85)))

out_path <- file.path(FIGURES_DIR, "FigureS_time_dependent_auc.png")
ggsave(out_path, fig, width = 8, height = 5, dpi = 300)

cat(sprintf("  Saved: %s\n", out_path))

# --- Report observed AUC values -------------------------------------------
cat("\nObserved AUC(t) values (with 95% CI):\n")
rep <- auc |>
  arrange(Cohort, Time_years) |>
  mutate(AUC   = sprintf("%.3f", AUC),
         CI95  = sprintf("[%.3f, %.3f]", AUC_lo, AUC_hi)) |>
  select(Cohort, Time_years, AUC, AUC_se, CI95)
print(rep, row.names = FALSE)

# --- Direction-of-travel check (3y vs 10y) --------------------------------
direction <- auc |>
  filter(Time_years %in% c(3, 10)) |>
  select(Cohort, Time_years, AUC) |>
  tidyr::pivot_wider(names_from = Time_years, values_from = AUC,
                     names_prefix = "AUC_") |>
  mutate(Delta_10y_minus_3y = AUC_10 - AUC_3)

cat("\nDirection of travel 3y -> 10y (negative = AUC decays with time):\n")
print(as.data.frame(direction), row.names = FALSE)

log_step("figure_time_dependent_auc.R: done")
