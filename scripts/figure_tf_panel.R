#!/usr/bin/env Rscript
# ==============================================================================
# Figure: multi-cohort panel of top robust TFs (HR + CI)
# Requires: ulm_collectri.R + ulm_collectri_validation.R already executed
# ==============================================================================

library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(patchwork)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")

# ggrepel places labels at random. A fixed seed (SEED = 55 in _config.R,
# which this script does not source) makes the figure identical across runs.
REPEL_SEED <- 55L

# Printed at 0.95 of the text width (about 15 cm), i.e. at 0.665 of the 9 in
# canvas. TEXT_SIZE is the size of the axis numbers and axis titles (11 pt,
# 7.3 pt printed). BASE_SIZE only sets the theme spacing (margins, legend
# keys) and the legend text (0.8 * 12 = 9.6 pt, 6.4 pt printed).
BASE_SIZE   <- 12
TEXT_SIZE   <- 11
LABEL_SIZE  <- 3.3   # ggrepel label size in mm (9.4 pt, 6.2 pt printed)
HR_BREAKS   <- c(0.3, 0.5, 0.7, 1, 1.5, 2, 3)

# Okabe-Ito palette (colour-blind safe)
OI_BLUE    <- "#0072B2"
OI_ORANGE  <- "#E69F00"
OI_PURPLE  <- "#CC79A7"
OI_GREY    <- "#999999"
OI_BLACK   <- "#000000"

# %+replace% swaps whole elements, so `text` needs its size here: without it
# every text element falls back to the ggplot2 default whatever base_size is.
theme_tnbc <- function(base_size = 11, text_size = TEXT_SIZE) {
  theme_minimal(base_size = base_size) %+replace%
    theme(
      text             = element_text(color = OI_BLACK, size = text_size),
      axis.text        = element_text(color = "#555555"),
      axis.title       = element_text(color = OI_BLACK, face = "bold"),
      axis.line        = element_line(color = OI_BLACK, linewidth = 0.4),
      panel.grid.major = element_line(color = "#E8E9EB", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      plot.title       = element_text(color = OI_BLACK, face = "bold",
                                      hjust = 0, size = rel(1.1),
                                      margin = margin(b = 3)),
      plot.subtitle    = element_text(color = "#555555", hjust = 0,
                                      size = rel(0.95),
                                      margin = margin(b = 6)),
      strip.text       = element_text(color = OI_BLACK, face = "bold")
    )
}

# --- Load data ---------------------------------------------------------------

scanb_cox <- readRDS(file.path(RESULTS_DIR, "tf_univariate_cox.rds"))
tcga_cox  <- readRDS(file.path(RESULTS_DIR, "tf_univariate_cox_tcga.rds"))
met_cox   <- readRDS(file.path(RESULTS_DIR, "tf_univariate_cox_metabric.rds"))
robust    <- readRDS(file.path(RESULTS_DIR, "tf_robust_scanb_metabric.rds"))

# Top 20 direction-concordant TFs by SCAN-B p-value
top_tfs <- robust %>% arrange(p_scanb) %>% head(20) %>% pull(TF)

# Build combined data frame for plotting
build_df <- function(df, tfs, cohort) {
  df %>% filter(TF %in% tfs) %>%
    mutate(Cohort = cohort) %>%
    select(TF, HR, CI_low, CI_up, p_value, p_adj, Cohort)
}

combined <- bind_rows(
  build_df(scanb_cox, top_tfs, "SCAN-B"),
  build_df(met_cox,   top_tfs, "METABRIC"),
  build_df(tcga_cox,  top_tfs, "TCGA")
) %>%
  mutate(Cohort = factor(Cohort, levels = c("SCAN-B", "METABRIC", "TCGA")),
         TF = factor(TF, levels = rev(top_tfs)),
         significant = p_adj < 0.05)

# --- Panel A: forest plot side-by-side ---------------------------------------

# group = Cohort so that points and error bars dodge identically
fig_forest <- ggplot(combined, aes(x = HR, y = TF, color = Cohort,
                                   group = Cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = OI_GREY,
             linewidth = 0.4) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_up),
                 height = 0, linewidth = 0.6,
                 position = position_dodge(width = 0.7)) +
  geom_point(aes(shape = significant), size = 2.5,
             position = position_dodge(width = 0.7)) +
  scale_color_manual(values = c("SCAN-B" = OI_BLUE,
                                "METABRIC" = OI_PURPLE,
                                "TCGA" = OI_ORANGE)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                     breaks = c(TRUE, FALSE),
                     labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "n.s."),
                     name = NULL) +
  scale_x_log10(breaks = HR_BREAKS, labels = as.character(HR_BREAKS)) +
  labs(x = "Hazard ratio (95% CI, log scale)", y = NULL,
       title = "Top 20 direction-concordant TFs (by SCAN-B p-value)",
       subtitle = "ULM (decoupleR) with CollecTRI, univariate Cox per TF",
       color = NULL) +
  theme_tnbc(base_size = BASE_SIZE) +
  theme(legend.position = "right",
        legend.box = "vertical",
        # explicit size: the default rel(0.8) of TEXT_SIZE gives 8.8 pt
        # (5.9 pt printed)
        legend.text = element_text(size = 0.8 * BASE_SIZE))

# --- Panel B: HR correlation SCAN-B vs METABRIC (all robust TFs) ------------

corr_df <- robust %>%
  select(TF, HR_scanb, HR_metabric, HR_tcga, p_scanb = p_scanb)

# Label the 10 TFs with the smallest SCAN-B p-value. The other TFs get an
# empty label so that ggrepel keeps every label clear of every point.
label_tfs <- corr_df %>% arrange(p_scanb) %>% head(10) %>% pull(TF)
corr_df$label <- ifelse(corr_df$TF %in% label_tfs, corr_df$TF, "")

# Shared ggrepel settings for panels B and C.
# - min.segment.length = 0 draws a leader line for every label.
# - box.padding = 0.3 keeps every label at least about 2 mm (canvas) from any
#   dot centre and 3 mm from any other label.
# - point.padding = 0.2 stops each leader line 0.5 mm short of its own dot. In
#   ggrepel 0.9.7 point.padding hardly moves the labels, it mainly sets that
#   gap, and a value such as 0.45 ends some lines inside the clusters nearer
#   a neighbouring dot than their own.
# - The white halo (bg.color) keeps the dashed and dotted lines off the text.
# `nudge` gives, in log2(HR) units, the offset of each label from its dot (the
# leader line still ends at the dot). The offsets are set on the canvas so
# that ggrepel finds nothing to resolve and leaves every label where it
# starts. In each panel every leader line
# - is at most 1.41 cm long on the canvas (0.94 cm printed),
# - reaches its dot from a side where no other dot lies, ends nearer its own
#   dot than any other and passes at least 0.4 mm from the edge of any other
#   dot (IRF2 in panel B reaches the lowest dot of the ELF2, IRF2, TBX21 trio
#   through the gap between STAT5A and NFATC2),
# - crosses no other leader line and no label.
# Every label keeps at least 2 mm from the dashed and dotted lines and at
# least 1.9 mm from the edge of any dot, and the offsets favour labels that
# sit nearer their own dot than any other.
repel_labels <- function(nudge = list()) {
  off <- function(i) vapply(corr_df$TF, function(tf)
    if (tf %in% names(nudge)) nudge[[tf]][i] else 0, numeric(1),
    USE.NAMES = FALSE)
  ggrepel::geom_text_repel(
    aes(label = label),
    size = LABEL_SIZE, max.overlaps = Inf, min.segment.length = 0,
    box.padding = 0.3, point.padding = 0.2, force = 3, force_pull = 0.5,
    nudge_x = off(1), nudge_y = off(2),
    max.iter = 50000, max.time = 5, segment.color = OI_GREY,
    segment.size = 0.3, color = OI_BLACK, bg.color = "white", bg.r = 0.12,
    seed = REPEL_SEED)
}

NUDGE_B <- list(IRF4 = c(-0.169, 0.250), IRF1 = c(-0.032, 0.284),
                RUNX1 = c(0.323, -0.063), RUNX3 = c(0.173, -0.329),
                CREB3 = c(0.109, 0.310), STAT5A = c(0.572, -0.093),
                IRF2 = c(0.251, -0.182), POU2AF1 = c(-0.129, 0.190),
                BRD4 = c(0.297, -0.352), CIITA = c(0.456, -0.059))
NUDGE_C <- list(IRF4 = c(-0.093, 0.185), IRF1 = c(0.366, -0.160),
                RUNX1 = c(-0.232, 0.139), RUNX3 = c(-0.049, -0.630),
                CREB3 = c(-0.254, -0.098), STAT5A = c(0.093, 0.185),
                IRF2 = c(-0.468, 0.157), POU2AF1 = c(0.126, -0.346),
                BRD4 = c(0.241, -0.034), CIITA = c(0.108, -0.325))

fig_corr <- ggplot(corr_df, aes(x = log2(HR_scanb), y = log2(HR_metabric))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = OI_GREY,
             linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = OI_GREY,
             linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              color = OI_GREY, linewidth = 0.4) +
  geom_point(color = OI_PURPLE, size = 2, alpha = 0.8) +
  repel_labels(NUDGE_B) +
  labs(x = "log2(HR) SCAN-B", y = "log2(HR) METABRIC",
       title = "SCAN-B vs METABRIC",
       subtitle = sprintf("%d direction-concordant TFs, dotted line x = y",
                          nrow(corr_df))) +
  theme_tnbc(base_size = BASE_SIZE)

# --- Panel C: same for TCGA (to show the low-power reality) -----------------

fig_tcga <- ggplot(corr_df, aes(x = log2(HR_scanb), y = log2(HR_tcga))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = OI_GREY,
             linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = OI_GREY,
             linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              color = OI_GREY, linewidth = 0.4) +
  geom_point(color = OI_ORANGE, size = 2, alpha = 0.8) +
  repel_labels(NUDGE_C) +
  labs(x = "log2(HR) SCAN-B", y = "log2(HR) TCGA",
       title = "SCAN-B vs TCGA (18 events)",
       subtitle = sprintf("%d of %d TFs in the opposite direction to SCAN-B",
                          sum(sign(log(corr_df$HR_tcga)) != sign(log(corr_df$HR_scanb))),
                          nrow(corr_df))) +
  theme_tnbc(base_size = BASE_SIZE)

# --- Compose panel ----------------------------------------------------------

panel <- fig_forest / (fig_corr | fig_tcga) +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 15))

ggsave(file.path(FIGURES_DIR, "Figure_TF_multicohort.png"),
       panel, width = 9, height = 10, dpi = 300)

cat(sprintf("Saved: %s\n",
            file.path(FIGURES_DIR, "Figure_TF_multicohort.png")))
