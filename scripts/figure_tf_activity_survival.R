#!/usr/bin/env Rscript
# ==============================================================================
# Supplementary figure of the top TFs associated with OS in SCAN-B, drawn
# from results/tf_univariate_cox.tsv written by ulm_collectri.R
#
# Output: figures/FigureS_tf_activity_survival.png
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

FDR_CUT <- 0.05  # same FDR cut as the TF count logged by ulm_collectri.R

tf_cox <- read.delim(file.path(RESULTS_DIR, "tf_univariate_cox.tsv"),
                     stringsAsFactors = FALSE) %>%
  arrange(p_adj)
top_tfs <- tf_cox %>% filter(p_adj < FDR_CUT) %>% head(15)
stopifnot(nrow(top_tfs) == 15)

# Log x axis: most of the 15 HRs lie between 0.5 and 0.9, which a linear axis
# with ticks at 1 and 2 cannot resolve. Printed at 0.75 of the text width
# (about 12 cm), so the 5.5 in canvas keeps the axis text above 7 pt.
HR_BREAKS <- c(0.4, 0.5, 0.7, 1, 1.5, 2, 3)

fig_tf <- ggplot(top_tfs, aes(x = HR, y = reorder(TF, -HR))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#999999") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_up), orientation = "y",
                width = 0.3, color = "#D55E00", linewidth = 0.5) +
  geom_point(size = 2.2, color = "#D55E00") +
  scale_x_log10(breaks = HR_BREAKS, labels = as.character(HR_BREAKS)) +
  labs(x = "Hazard ratio (95% CI, log scale)", y = NULL,
       title = "TFs associated with OS (ULM with CollecTRI)",
       subtitle = sprintf("Top %d TFs by adjusted p, univariate Cox, FDR < %.2f",
                          nrow(top_tfs), FDR_CUT)) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        axis.text = element_text(color = "#333333"),
        plot.title.position = "plot")
ggsave(file.path(FIGURES_DIR, "FigureS_tf_activity_survival.png"),
       fig_tf, width = 5.5, height = 5, dpi = 300)

log_step(sprintf("Saved FigureS_tf_activity_survival.png (%d TFs: %s)",
                 nrow(top_tfs), paste(top_tfs$TF, collapse = ", ")))
print(top_tfs[, c("TF", "HR", "CI_low", "CI_up", "p_adj")], row.names = FALSE)
