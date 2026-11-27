#!/usr/bin/env Rscript
# ==============================================================================
# Main figure mosaics of the TNBC-19 manuscript
#
# Assembles the 5 MAIN figures of the manuscript from results/*.tsv and
# results/*.rds. Draws vector panels where the source is a results table or
# model, and embeds pre-rendered figures/*.png where the panel needs raw
# patient data (KM curves, Schoenfeld residuals, nomogram). Runs LOCALLY with
# no raw data. The panels drawn here take their cohort colours from
# COHORT_PAL. Embedded PNGs keep the colours of the scripts that render them.
#
# Per-panel cascade: draw -> embed fallback PNG -> labelled placeholder, the
# last only in a layout-only run (see placeholder_or_stop() below). A complete
# run writes 10 files (5 PNG + 5 SVG).
#
# Figures:
# Files, objects and panel labels follow the figure numbers of the manuscript
# (order of first citation), not the order of the blocks below:
#   Figure2_main  Early prognostic window: A period-split forest,
#                 B KM METABRIC, C Schoenfeld
#   Figure1_main  Discrimination and benchmark: A KM SCAN-B training,
#                 B C-index forest
#   Figure3_main  Clinical utility: A calibration, B incremental value
#   Figure5_main  Immune-infiltration axis: A immune correlation,
#                 B risk by subtype
#   Figure4_main  Independence and nomogram: A multivariable forest,
#                 B nomogram
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr, warn.conflicts = FALSE)
})

source(file.path(here::here(), "scripts", "_config.R"))
# SIGNATURE_LABELS / sig_label(): never print a raw internal signature key.
source(file.path(here::here(), "scripts",
                 "signatures.R"))
set.seed(SEED)

# --- Okabe-Ito palette + FIXED per-cohort colours ----------------------------
OI <- c(black = "#000000", orange = "#E69F00", skyblue = "#56B4E9",
        green = "#009E73", yellow = "#F0E442", blue = "#0072B2",
        vermillion = "#D55E00", purple = "#CC79A7", grey = "#999999")
oi <- function(...) unname(OI[c(...)])

# One colour per cohort for the panels drawn in this script
COHORT_PAL <- c(
  "SCAN-B_train" = OI[["black"]],      "SCAN-B training" = OI[["black"]],
  "SCAN-B_test"  = OI[["blue"]],       "SCAN-B test"     = OI[["blue"]],
  "TCGA"         = OI[["orange"]],
  "METABRIC"     = OI[["green"]],
  "FUSCC"        = OI[["vermillion"]], "FUSCC (RFS)"     = OI[["vermillion"]])

# Every main figure is saved FIG_W inches wide and printed at the full text
# width (16 cm, 6.3 in), a reduction to about 0.66. With base_size 12 the
# smallest theme text (axis and legend text, 0.8 x 12 = 9.6 pt) prints at
# about 6.4 pt. Embedded PNGs are sized in their own scripts for the same
# printed minimum.
FIG_W <- 9.5

theme_main <- function(base_size = 12) {
  theme_minimal(base_size = base_size) %+replace%
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      axis.title       = element_text(face = "bold", size = rel(0.95)),
      axis.text        = element_text(color = "grey20"),
      plot.title       = element_text(face = "bold", hjust = 0, size = rel(1.05),
                                       margin = margin(b = 4)),
      plot.title.position = "plot",
      plot.subtitle    = element_text(color = "grey35", hjust = 0, size = rel(0.82),
                                       margin = margin(b = 6)),
      legend.position  = "top", legend.title = element_blank(),
      # %+replace% drops the default strip margin, without it the strip is
      # as tall as the cap height and descenders (p, parentheses) are clipped
      strip.text       = element_text(face = "bold", size = rel(0.95),
                                      margin = margin(4, 4, 4, 4)),
      plot.tag         = element_text(face = "bold", size = rel(1.4)))
}
# Panel letters. Added with & to every panel of a figure, embedded PNGs
# included (their cowplot theme has a smaller tag with another vertical
# justification), so that the letters of one row sit at the same height.
TAG_THEME <- theme(plot.tag = element_text(face = "bold", size = 16.8,
                                           colour = "black", hjust = 0, vjust = 1))

read_tsv <- function(fname) {
  read.delim(file.path(RESULTS_DIR, fname), check.names = FALSE,
             stringsAsFactors = FALSE)
}
placeholder <- function(label) {
  ggplot() +
    annotate("text", x = 0, y = 0.1, label = "PANEL NOT BUILT",
             fontface = "bold", size = 8, color = OI[["vermillion"]]) +
    annotate("text", x = 0, y = -0.15, label = label, size = 3.5, color = "grey30") +
    xlim(-1, 1) + ylim(-1, 1) + theme_void()
}
embed_png <- function(png_name) {
  path <- file.path(FIGURES_DIR, png_name)
  if (!file.exists(path)) stop("PNG not found: ", png_name)
  # valign = 1: an image narrower than its cell's aspect sits at the top of
  # the cell, under its panel letter, with any spare height below it
  cowplot::ggdraw() + cowplot::draw_image(magick::image_read(path), valign = 1)
}
# A "PANEL NOT BUILT" placeholder must never reach a manuscript figure
# silently. It is only allowed in an explicit layout-only run
# (FIGURES_ALLOW_PLACEHOLDERS=1). Otherwise a panel that cannot be built
# stops the script before the figure is written, so the figure file already
# on disk is left unchanged.
ALLOW_PLACEHOLDERS <- identical(Sys.getenv("FIGURES_ALLOW_PLACEHOLDERS"), "1")
placeholder_or_stop <- function(label, e) {
  if (ALLOW_PLACEHOLDERS) return(placeholder(label))
  stop(sprintf("[figures_main] panel '%s' could not be built: %s", label,
               conditionMessage(e)), call. = FALSE)
}
build_panel <- function(expr, label, fallback_png = NULL) {
  tryCatch(force(expr), error = function(e) {
    message(sprintf("[figures_main] panel '%s' FAILED: %s", label, conditionMessage(e)))
    if (!is.null(fallback_png)) {
      tryCatch(embed_png(fallback_png),
               error = function(e2) placeholder_or_stop(label, e2))
    } else placeholder_or_stop(label, e)
  })
}
save_fig <- function(plot, name, width, height) {
  ggplot2::ggsave(file.path(FIGURES_DIR, paste0(name, ".png")), plot,
                  width = width, height = height, dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(FIGURES_DIR, paste0(name, ".svg")), plot,
                  width = width, height = height, bg = "white",
                  device = svglite::svglite)
  log_step(sprintf("Saved %s .png/.svg (%g x %g in)", name, width, height))
}

log_step("Assembling 5 main figures")

# =============================================================================
# FIGURE 2  -  Early prognostic window
#   A: period-split HR forest by cohort (late estimates on < 10 events faded,
#      CIs beyond the axis drawn with an arrow at the clipped end)
#   B: KM by risk quartile in METABRIC (embedded, early Q4 drop)
#   C: Schoenfeld beta(t) decay in METABRIC (embedded)
# =============================================================================

# Typographic labels (code points keep the source ASCII, ragg and svglite
# render them with the default sans font): en dash, greater-than-or-equal
# sign and superscript two.
EN_DASH <- intToUtf8(8211); GEQ <- intToUtf8(8805); SUP2 <- intToUtf8(178)
LAB_EARLY <- paste0("0", EN_DASH, "5 y")
LAB_LATE  <- paste0(GEQ, "5 y")
# Late-window estimates resting on fewer events than this are faded
LATE_MIN_EVENTS <- 10L

het <- tryCatch(read_tsv("cohort_heterogeneity.tsv"), error = function(e) NULL)
if (!is.null(het)) het <- het[grepl("^Early-window", het$Analysis), ]
# Pooled HR formatted from the unrounded columns, since rounding the 3-decimal
# ones again turns 1.2349 into 1.24. A table without them stops the script,
# as a panel that cannot be built does.
HET_UNROUNDED <- c("Pooled_HR_unrounded", "Pooled_CI_lo_unrounded",
                   "Pooled_CI_hi_unrounded")
het_ok <- !is.null(het) && all(HET_UNROUNDED %in% names(het))
if (!is.null(het) && !het_ok && !ALLOW_PLACEHOLDERS)
  stop("[figures_main] cohort_heterogeneity.tsv has no unrounded pooled columns, ",
       "re-run heterogeneity_power.R", call. = FALSE)
het_lab <- if (het_ok) sprintf("Early-window pooled HR %.2f (%.2f%s%.2f), I%s = %.0f%%",
                               het$Pooled_HR_unrounded[1], het$Pooled_CI_lo_unrounded[1],
                               EN_DASH, het$Pooled_CI_hi_unrounded[1], SUP2,
                               het$I2_pct[1]) else ""

f2a <- build_panel({
  cohort_order <- c("TCGA", "SCAN-B_test", "FUSCC", "Wang", "METABRIC")
  ph <- read_tsv("cohort_ph_sensitivity.tsv") %>%
    filter(Model %in% c("Period 0-5y", "Period 5y+"), !is.na(HR),
           Cohort %in% cohort_order) %>%
    mutate(Period = factor(ifelse(Model == "Period 0-5y", LAB_EARLY, LAB_LATE),
                           levels = c(LAB_EARLY, LAB_LATE)),
           # events feeding each late estimate flag interpretability
           interpretable = !(Period == LAB_LATE & Events < LATE_MIN_EVENTS),
           # numeric y with a manual dodge: late above, early below
           y = match(Cohort, cohort_order) +
             ifelse(Period == LAB_LATE, 0.15, -0.15))
  # Display labels: spaces instead of underscores, non-OS endpoint flagged
  ylabs <- gsub("_", " ", cohort_order)
  ep <- ph$Endpoint[match(cohort_order, ph$Cohort)]
  ylabs <- ifelse(!is.na(ep) & ep != "OS", sprintf("%s (%s)", ylabs, ep), ylabs)
  XCAP <- c(min(0.4, min(ph$HR) / 1.2), max(12, max(ph$HR) * 1.2))
  # CI whiskers clipped to the axis. A clipped end gets an arrow, not a cap
  wh <- rbind(
    transform(ph, xend = pmax(CI_lo, XCAP[1]), clipped = CI_lo < XCAP[1]),
    transform(ph, xend = pmin(CI_hi, XCAP[2]), clipped = CI_hi > XCAP[2]))
  CAP_H <- 0.07
  ggplot(ph, aes(x = HR, y = y, color = Period, alpha = interpretable)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = OI[["grey"]]) +
    geom_segment(data = subset(wh, !clipped), aes(xend = xend, yend = y),
                 linewidth = 0.5) +
    geom_segment(data = subset(wh, !clipped),
                 aes(x = xend, xend = xend, y = y - CAP_H, yend = y + CAP_H),
                 linewidth = 0.5, show.legend = FALSE) +
    geom_segment(data = subset(wh, clipped),
                 aes(x = HR, xend = xend, yend = y), linewidth = 0.5,
                 arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
                 show.legend = FALSE) +
    geom_point(size = 2.9) +
    scale_x_log10(limits = XCAP, breaks = c(0.5, 1, 2, 5, 10)) +
    scale_y_continuous(breaks = seq_along(cohort_order), labels = ylabs,
                       limits = c(0.6, length(cohort_order) + 0.4)) +
    scale_color_manual(values = setNames(oi("vermillion", "blue"),
                                         c(LAB_EARLY, LAB_LATE))) +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.25), guide = "none") +
    labs(x = "Hazard ratio per 1-SD (log scale, 95% CI)", y = NULL,
         title = "HR per 1-SD in the first 5 years and thereafter",
         subtitle = sprintf("%s.\nFaded late (%s) estimates rest on fewer than %d events",
                            het_lab, LAB_LATE, LATE_MIN_EVENTS)) +
    theme_main() + theme(panel.grid.minor.y = element_blank())
}, "Fig2A period-split forest", fallback_png = "FigureS_cohort_ph_sensitivity.png")

f2b <- build_panel(embed_png("FigureS_km_quartiles_METABRIC.png"),
                   "Fig2B KM METABRIC", fallback_png = "FigureS_km_quartiles_METABRIC.png")
f2c <- build_panel(embed_png("FigureS_metabric_ph_sensitivity.png"),
                   "Fig2C Schoenfeld", fallback_png = "FigureS_metabric_ph_sensitivity.png")

# The forest and the METABRIC KM share the top row. The Schoenfeld and
# period-split PNG has two side-by-side plots, so it takes the full width
# of the bottom row, where its text keeps the size it has in the supplement.
# free(): an embedded PNG is not aligned to the panel area of its neighbour,
# so it fills its whole cell instead of the neighbour's plotting area. A flat
# design layout, because free() fails inside a nested patchwork (1.3.2).
# Equal column widths draw the 4.1-in KM PNG at about 0.96 of its size
# (its 11 pt text prints at about 7 pt).
fig2 <- f2a + free(f2b) + free(f2c) +
  plot_layout(design = "AB\nCC", widths = c(1, 1), heights = c(1.12, 1)) +
  plot_annotation(tag_levels = "A") & TAG_THEME
save_fig(fig2, "Figure2_main", width = FIG_W, height = 8.8)

# =============================================================================
# FIGURE 1  -  Discrimination + benchmark
#   A: KM by risk quartile in SCAN-B training (embedded, clean separation)
#   B: benchmark C-index forest vs published signatures
# =============================================================================

f1a <- build_panel(embed_png("FigureS_km_quartiles_SCAN-B_train.png"),
                   "Fig1A KM train", fallback_png = "FigureS_km_quartiles_SCAN-B_train.png")

f1b <- build_panel({
  # The complete competitor panel declared in Methods: the two established
  # assays, all ten TNBC-specific signatures and the Conte 2024 B-cell (IGG)
  # signature, so the figure shows every comparison the manuscript claims.
  # Labels resolved through SIGNATURE_LABELS: some raw keys do not name the
  # first author of the cited paper.
  keep <- c("TNBC_19", "PAM50", "OncotypeDX", "Chen2022_6gene", "Yang_3",
            "Keenan_2", "Wu2022_ferroptosis", "Pu2022_necroptosis",
            "Zhu2022_cuproptosis", "Zhang2023_EMT", "Xu2023_stemness",
            "Song2024_immune", "Sato2024_immuneRec", "Conte2024_IGG")
  # Primary row per signature: published coefficients, else the published
  # scoring algorithm (Conte 2024), else PC1 (same rule as
  # benchmark_primary.tsv)
  primary <- read_tsv("benchmark_fair.tsv") %>%
    filter(Scaling == "external", Signature %in% keep) %>%
    group_by(Cohort, Signature) %>%
    arrange(factor(Method, levels = c("Coefs", "Published", "PC1", "MeanZ")),
            .by_group = TRUE) %>%
    slice_head(n = 1) %>% ungroup() %>% filter(!is.na(C)) %>%
    mutate(Signature = factor(sig_label(Signature),
                              levels = rev(sig_label(keep))),
           Cohort = factor(Cohort, levels = c("SCAN-B_test", "TCGA", "METABRIC"),
                           labels = c("SCAN-B test", "TCGA", "METABRIC")),
           Highlight = ifelse(Signature == "TNBC-19", "TNBC-19", "Other signatures"),
           Fairness = ifelse(Fair, "Independent", "Trained on this cohort"))
  ggplot(primary, aes(x = C, y = Signature, color = Highlight, shape = Fairness)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = OI[["grey"]]) +
    geom_errorbar(aes(xmin = CI_lo, xmax = CI_up), orientation = "y",
                  width = 0.3, linewidth = 0.4) +
    geom_point(size = 2.6) +
    facet_wrap(~ Cohort, nrow = 1) +
    scale_x_continuous(limits = c(0.3, 0.95), breaks = c(0.5, 0.7, 0.9)) +
    scale_color_manual(values = c("TNBC-19" = oi("vermillion"), "Other signatures" = oi("grey"))) +
    scale_shape_manual(values = c("Independent" = 16, "Trained on this cohort" = 1)) +
    labs(x = "Harrell's C-index (95% CI)", y = NULL,
         title = "TNBC-19 vs published TNBC and\nbreast-cancer signatures",
         subtitle = paste0("Published coefficients or scoring algorithm where available,\n",
                           "else external-scaled PC1. Open symbol: signature trained\n",
                           "on the evaluation cohort")) +
    theme_main() + theme(panel.grid.major.y = element_blank(),
                         legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
                         legend.margin = margin(0, 0, 0, 0))
}, "Fig1B benchmark forest", fallback_png = "Figure_benchmark_forest.png")

# Panel A gets enough width for the 4.1-in KM PNG to be drawn at about 0.93
# of its size, so that its 11 pt text prints at about 6.8 pt
fig1 <- (free(f1a) | f1b) + plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "A") & TAG_THEME
save_fig(fig1, "Figure1_main", width = FIG_W, height = 5)

# =============================================================================
# FIGURE 3  -  Clinical utility (calibration + incremental value)
#   A: 5-year calibration (SCAN-B training + METABRIC only)
#   B: incremental value over clinical model in METABRIC (dC, NRI, IDI)
# =============================================================================

f3a <- build_panel({
  cal <- read_tsv("calibration_5y.tsv") %>%
    filter(Cohort %in% c("SCAN-B_train", "METABRIC")) %>%
    mutate(Cohort = factor(Cohort, levels = c("SCAN-B_train", "METABRIC"),
                           labels = c("SCAN-B training", "METABRIC")))
  ggplot(cal, aes(x = Predicted, y = Observed, color = Cohort)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = OI[["grey"]]) +
    geom_smooth(method = "loess", se = FALSE, linewidth = 0.7, span = 1) +
    geom_point(size = 2.2) +
    scale_color_manual(values = COHORT_PAL[c("SCAN-B training", "METABRIC")]) +
    coord_equal(xlim = c(0, 0.6), ylim = c(0, 0.6)) +
    labs(x = "Predicted 5y event prob.", y = "Observed 5y event prob.",
         title = "Calibration at 5 years") +
    theme_main()
}, "Fig3A calibration", fallback_png = "FigureS_calibration_5y.png")

f3b <- build_panel({
  ms <- read_tsv("multivariable_metabric_sens.tsv")
  gv <- function(k) as.numeric(ms$Value[ms$Metric == k])
  # Verdict of the likelihood-ratio test of adding the score to the clinical
  # model, read from the table (never typed in). A missing value stops the
  # panel like any other build failure
  lrt_p <- gv("LRT signature-add p unrounded")
  if (length(lrt_p) != 1 || is.na(lrt_p))
    stop("'LRT signature-add p unrounded' missing from multivariable_metabric_sens.tsv")
  lrt_lab <- if (lrt_p < 0.001) "LRT p < 0.001" else
    paste("LRT p =", formatC(signif(lrt_p, 2), digits = 2, format = "fg", flag = "#"))
  lrt_lab <- if (lrt_p >= 0.05)
    sprintf("No added value over clinical variables detected (%s)", lrt_lab) else
    sprintf("Added value over clinical variables (%s)", lrt_lab)
  # METABRIC added-value metrics, so every number in this panel is METABRIC
  rc <- read_tsv("multivariable_metabric_reclassification.tsv")
  rv <- function(k) as.numeric(rc$Value[rc$Metric == k])
  disc <- data.frame(Panel = "Discrimination (C-index)",
                     label = c("Clinical", "Clinical + signature"),
                     value = c(gv("C (clinical only)"), gv("C (signature + clinical)")),
                     lo = NA, hi = NA, type = "point")
  recl <- data.frame(Panel = "Improvement (vs clinical)",
                     label = c("Delta C-index", "Continuous NRI", "IDI (5y)"),
                     value = c(rv("Delta C-index (full - clinical)"),
                               rv("IPCW continuous NRI"), rv("IPCW IDI (5y)")),
                     lo = c(rv("Delta C 95% CI lower"), rv("IPCW continuous NRI CI lower"),
                            rv("IPCW IDI CI lower")),
                     hi = c(rv("Delta C 95% CI upper"), rv("IPCW continuous NRI CI upper"),
                            rv("IPCW IDI CI upper")), type = "ci")
  dat <- rbind(disc, recl)
  dat$label <- factor(dat$label, levels = rev(c("Clinical", "Clinical + signature",
                                                "Delta C-index", "Continuous NRI", "IDI (5y)")))
  dat$Panel <- factor(dat$Panel, levels = c("Discrimination (C-index)", "Improvement (vs clinical)"))
  vl <- data.frame(Panel = factor(levels(dat$Panel), levels = levels(dat$Panel)), x = c(0.5, 0))
  ggplot(dat, aes(x = value, y = label)) +
    geom_vline(data = vl, aes(xintercept = x), linetype = "dashed", color = OI[["grey"]]) +
    geom_errorbar(data = subset(dat, type == "ci"), aes(xmin = lo, xmax = hi),
                  orientation = "y", width = 0.2, linewidth = 0.5, color = OI[["blue"]]) +
    geom_point(data = subset(dat, type == "ci"), size = 2.8, color = OI[["blue"]]) +
    geom_point(data = subset(dat, type == "point"), aes(color = label), size = 3.4) +
    scale_color_manual(values = c("Clinical" = oi("grey"),
                                  "Clinical + signature" = oi("vermillion")), guide = "none") +
    facet_wrap(~ Panel, scales = "free_x", nrow = 1) +
    labs(x = NULL, y = NULL, title = "Incremental prognostic value (METABRIC)",
         subtitle = sprintf("Clinical C = %.3f, +signature C = %.3f\n%s",
                            gv("C (clinical only)"), gv("C (signature + clinical)"),
                            lrt_lab)) +
    theme_main()
}, "Fig3B incremental value")

fig3 <- (f3a | f3b) + plot_layout(widths = c(1, 1.6)) +
  plot_annotation(tag_levels = "A") & TAG_THEME
save_fig(fig3, "Figure3_main", width = FIG_W, height = 4.4)

# =============================================================================
# FIGURE 5  -  Immune-infiltration axis
#   A: Spearman risk vs Bindea immune infiltration
#   B: risk score across molecular subtypes (ordered by median, global KW p)
# =============================================================================

# Display names of the immune gene sets (keys as written by
# immune_infiltration.R). A gene set without a display name stops the panel.
IMMUNE_LABELS <- c(
  CD8_Tcells = "CD8+ T cells",      TILs_general  = "General TILs",
  IFN_signature = "Interferon",     Th1           = "T helper 1 cells",
  Tregs = "Regulatory T cells",     Exhaustion    = "T-cell exhaustion",
  NK_cells = "NK cells",            B_cells       = "B cells",
  Cytotoxic = "Cytotoxic cells",    Macrophages   = "Macrophages")

f5a <- build_panel({
  im <- read_tsv("immune_correlation.tsv")
  miss <- setdiff(im$CellType, names(IMMUNE_LABELS))
  if (length(miss)) stop("no display name for immune gene set(s): ",
                         paste(miss, collapse = ", "))
  im <- im %>%
    mutate(CellType = unname(IMMUNE_LABELS[CellType]),
           Signif = ifelse(p_adj < 0.05, "FDR < 0.05", "n.s."),
           CellType = reorder(CellType, rho))
  ggplot(im, aes(x = rho, y = CellType, fill = Signif)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, color = "grey40", linewidth = 0.4) +
    scale_fill_manual(values = c("FDR < 0.05" = oi("blue"), "n.s." = oi("grey"))) +
    labs(x = "Spearman rho (risk score vs infiltration)", y = NULL,
         title = "Risk score is inversely correlated\nwith immune infiltration") +
    theme_main() + theme(legend.position = "none",
                         plot.margin = margin(5.5, 18, 5.5, 5.5))
}, "Fig5A immune correlation", fallback_png = "FigureS_immune_correlation.png")

f5b <- build_panel({
  tn <- read_tsv("tnbc_subtypes_signed.tsv")
  long <- rbind(
    data.frame(Classifier = "Lehmann",  Subtype = tn$lehmann,  risk = tn$risk),
    data.frame(Classifier = "Burstein", Subtype = tn$burstein, risk = tn$risk))
  long <- subset(long, !is.na(Subtype) & Subtype != "" & !is.na(risk))
  if (nrow(long) == 0) stop("no subtype rows")
  long$Classifier <- factor(long$Classifier, levels = c("Lehmann", "Burstein"))
  # order subtypes within each classifier by median risk (gradient visible)
  med <- tapply(long$risk, list(long$Subtype), median)
  long$Subtype <- factor(long$Subtype, levels = names(sort(med)))
  kw <- sapply(levels(long$Classifier), function(cl) {
    d <- droplevels(subset(long, Classifier == cl))
    kruskal.test(risk ~ Subtype, data = d)$p.value
  })
  klab <- data.frame(Classifier = factor(names(kw), levels = levels(long$Classifier)),
                     # two lines, so that it fits the narrower Burstein facet
                     lab = paste0("Kruskal", intToUtf8(8211), "Wallis\n",
                                  vapply(kw, format_p, "")))
  ggplot(long, aes(x = Subtype, y = risk, fill = Classifier)) +
    geom_violin(scale = "width", alpha = 0.55, linewidth = 0.3, color = "grey45") +
    geom_boxplot(width = 0.15, outlier.size = 0.35, fill = "white", linewidth = 0.3) +
    # white borderless box, so that the grid lines do not cross the label
    geom_label(data = klab, aes(x = -Inf, y = Inf, label = lab), hjust = 0, vjust = 1,
               size = 9.6 / .pt, lineheight = 0.95, inherit.aes = FALSE,
               fill = "white", border.colour = NA, label.r = unit(0, "lines"),
               label.padding = unit(0.2, "lines"), text.colour = "grey25") +
    # facet width proportional to the number of subtypes, so that the six
    # Lehmann labels get more room than the four of Burstein
    facet_grid(~ Classifier, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = oi("purple", "skyblue"), guide = "none") +
    # headroom above the violins for the Kruskal-Wallis label
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.13))) +
    labs(x = "Subtype (ordered by median risk)", y = "TNBC-19 risk score",
         # two lines like the title of A, so that both titles share their top
         title = "Risk score across molecular\nTNBC subtypes") +
    theme_main() + theme(axis.text.x = element_text(size = 10, color = "grey20"))
}, "Fig5B risk by subtype", fallback_png = "FigureS_tnbc_subtypes_signed.png")

fig5 <- (f5a | f5b) + plot_layout(widths = c(1, 1.45)) +
  plot_annotation(tag_levels = "A") & TAG_THEME
save_fig(fig5, "Figure5_main", width = FIG_W, height = 4.8)

# =============================================================================
# FIGURE 4  -  Independence + nomogram
#   A: multivariable forest, adjusted HR of the score + clinical covariates
#   B: nomogram (embedded)
# =============================================================================

f4a <- build_panel({
  # Full model rows of the coefficient table written by
  # multivariable_clinical.R (HR, Wald 95% CI beta +/- 1.96 SE)
  cf <- read_tsv("multivariable_cox_coefficients.tsv")
  cf <- cf[cf$model == "Signature + clinical", ]
  keep <- c("risk_score_std" = "Risk score (per 1-SD)",
            "pT_groupedT2" = "T2 vs T1", "pT_groupedT3plus" = "T3+ vs T1",
            "NHGG3" = paste0("Grade 3 vs 1", intToUtf8(8211), "2"),
            "LN" = "Node positive")
  idx <- match(names(keep), cf$term)
  if (anyNA(idx)) stop("terms missing from multivariable_cox_coefficients.tsv: ",
                       paste(names(keep)[is.na(idx)], collapse = ", "))
  fr <- data.frame(term = unname(keep),
                   HR = cf$HR[idx], lo = cf$CI_lo[idx], hi = cf$CI_hi[idx],
                   is_score = names(keep) == "risk_score_std")
  fr$term <- factor(fr$term, levels = rev(unname(keep)))
  ggplot(fr, aes(x = HR, y = term, color = is_score)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = OI[["grey"]]) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.5) +
    geom_point(size = 3) +
    scale_x_log10() +
    scale_color_manual(values = c("TRUE" = oi("vermillion"), "FALSE" = oi("blue")), guide = "none") +
    labs(x = "Adjusted hazard ratio (log scale, 95% CI)", y = NULL,
         title = "Multivariable Cox model, full SCAN-B cohort",
         subtitle = "Train + test pooled (in-sample), adjusted for age (natural spline, 3 df)") +
    theme_main()
}, "Fig4A multivariable forest")

f4b <- build_panel(embed_png("Figure_nomogram.png"),
                   "Fig4B nomogram", fallback_png = "Figure_nomogram.png")

# Forest above, nomogram below at the full width so that its axis labels
# print at a legible size (the PNG is 9 in wide, close to FIG_W)
fig4 <- (f4a / free(f4b)) + plot_layout(heights = c(2, 7.4)) +
  plot_annotation(tag_levels = "A") & TAG_THEME
save_fig(fig4, "Figure4_main", width = FIG_W, height = 9.6)

log_step("Done: 5 main figure mosaics (.png + .svg) written to figures/")
