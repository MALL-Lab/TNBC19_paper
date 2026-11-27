#!/usr/bin/env Rscript
# ==============================================================================
# C-index of TNBC-19 risk score within each TNBC subtype (Lehmann + Burstein)
#
# Question: does the signature discriminate uniformly across molecular
# subtypes, or is there heterogeneity by subtype?
#
# The C-index values are in-sample: the score was derived on the SCAN-B
# training split (80% of this cohort). They are therefore not drawn against
# the out-of-fold nested CV estimate, which answers a different question.
#
# Inputs:
#   results/tnbc_subtypes_signed.rds  (sample, risk, OS_days, OS_event,
#                                      lehmann, burstein)
#
# Outputs:
#   results/cindex_by_subtype.tsv
#   figures/FigureS_cindex_by_subtype.png
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(dplyr, warn.conflicts = FALSE)
  library(ggplot2)
  library(patchwork)
})

source(file.path(here::here(), "scripts", "_config.R"))

log_step("cindex_by_subtype.R: start")

# --- Okabe-Ito palette (matched to FigureS_tnbc_subtypes_signed.png) --------
OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_GREEN  <- "#009E73"
OI_PURPLE <- "#CC79A7"
OI_SKY    <- "#56B4E9"
OI_VERMIL <- "#D55E00"
OI_GREY   <- "#999999"
OI_BLACK  <- "#000000"
OI_YELLOW <- "#F0E442"

lehmann_colors  <- c(BL1 = OI_BLUE, BL2 = OI_SKY, IM = OI_GREEN,
                     M = OI_VERMIL, MSL = OI_PURPLE, LAR = OI_YELLOW)
burstein_colors <- c(LAR = OI_YELLOW, MES = OI_VERMIL,
                     BLIS = OI_BLUE, BLIA = OI_GREEN)

theme_forest <- function(base_size = 11) {
  theme_minimal(base_size = base_size) %+replace%
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(color = "#EEEEEE"),
          axis.text.y = element_text(color = "#333333"),
          axis.title = element_text(face = "bold"),
          legend.position = "none",
          plot.title = element_text(face = "bold", hjust = 0,
                                    size = rel(1.05)),
          plot.subtitle = element_text(color = "#555555",
                                       size = rel(0.85)))
}

# --- Load inputs ------------------------------------------------------------

df <- readRDS(file.path(RESULTS_DIR, "tnbc_subtypes_signed.rds"))
log_step(sprintf("Loaded tnbc_subtypes_signed.rds: n=%d, events=%d",
                 nrow(df), sum(df$OS_event)))

# --- Core per-subtype computation -------------------------------------------
# For each (classifier, subtype):
#   - N, Events
#   - Cox proportional hazards on the subtype subset (risk per 1-SD,
#     standardising within subtype for HR_per_SD interpretation)
#   - C-index via survival::concordance() with variance -> Wald 95% CI
# Skip rule:
#   - N < 10 or Events < 5 -> label "insufficient power" (results kept NA)

cindex_one <- function(sub_df, classifier, subtype) {
  N      <- nrow(sub_df)
  events <- sum(sub_df$OS_event)

  out <- data.frame(
    Classifier = classifier,
    Subtype    = subtype,
    N          = N,
    Events     = events,
    C_index    = NA_real_,
    CI_lo      = NA_real_,
    CI_hi      = NA_real_,
    HR_per_SD  = NA_real_,
    HR_p       = NA_real_,
    Note       = NA_character_,
    stringsAsFactors = FALSE
  )

  if (N < 10 || events < 5) {
    out$Note <- "insufficient power"
    return(out)
  }

  # Standardise risk within subtype so HR_per_SD is comparable across rows
  risk_sd <- sd(sub_df$risk, na.rm = TRUE)
  if (!is.finite(risk_sd) || risk_sd == 0) {
    out$Note <- "zero variance"
    return(out)
  }
  sub_df$risk_z <- sub_df$risk / risk_sd

  fit <- tryCatch(
    coxph(Surv(OS_days, OS_event) ~ risk_z, data = sub_df),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    out$Note <- "coxph failed"
    return(out)
  }

  conc <- survival::concordance(fit)
  c_hat   <- as.numeric(conc$concordance)
  c_se    <- sqrt(as.numeric(conc$var))
  out$C_index <- c_hat
  out$CI_lo   <- max(0, c_hat - 1.96 * c_se)
  out$CI_hi   <- min(1, c_hat + 1.96 * c_se)

  s <- summary(fit)
  out$HR_per_SD <- as.numeric(s$conf.int["risk_z", "exp(coef)"])
  out$HR_p      <- as.numeric(s$coefficients["risk_z", "Pr(>|z|)"])
  out$Note      <- "ok"
  out
}

compute_classifier <- function(df, col, classifier_name) {
  levels_ord <- levels(droplevels(df[[col]]))
  rows <- lapply(levels_ord, function(st) {
    sub_df <- df[!is.na(df[[col]]) & df[[col]] == st, , drop = FALSE]
    cindex_one(sub_df, classifier_name, st)
  })
  do.call(rbind, rows)
}

res_le <- compute_classifier(df, "lehmann",  "Lehmann")
res_bu <- compute_classifier(df, "burstein", "Burstein")
res <- rbind(res_le, res_bu)

cat("\n=== C-index by subtype ===\n")
print(res, row.names = FALSE)

# --- Write TSV --------------------------------------------------------------

out_tsv <- file.path(RESULTS_DIR, "cindex_by_subtype.tsv")
write.table(
  res[, c("Classifier", "Subtype", "N", "Events",
          "C_index", "CI_lo", "CI_hi", "HR_per_SD", "HR_p", "Note")],
  out_tsv, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA"
)
log_step(sprintf("Wrote %s", out_tsv))

# --- Forest plot ------------------------------------------------------------

build_panel <- function(tbl, classifier, pal, title) {
  tbl <- tbl[tbl$Classifier == classifier, , drop = FALSE]
  # Subtype order follows the palette (stable across panels)
  tbl$Subtype <- factor(tbl$Subtype, levels = rev(names(pal)))

  tbl$Label <- sprintf("%s (N=%d, E=%d)", as.character(tbl$Subtype),
                       tbl$N, tbl$Events)
  # Use Label as y-axis (keeps ordering via factor on Subtype)
  lbl_order <- tbl$Label[order(tbl$Subtype)]
  tbl$Label <- factor(tbl$Label, levels = lbl_order)

  # Points and CIs only for rows with a C-index, the others are annotated
  plot_tbl <- tbl[!is.na(tbl$C_index), , drop = FALSE]
  annot_tbl <- tbl[is.na(tbl$C_index), , drop = FALSE]

  x_lims <- c(0.30, 1.00)

  p <- ggplot(plot_tbl, aes(x = C_index, y = Label, color = Subtype)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = OI_GREY) +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi),
                   height = 0.25, linewidth = 0.5) +
    geom_point(size = 3) +
    scale_color_manual(values = pal, drop = FALSE) +
    scale_x_continuous(limits = x_lims,
                       breaks = c(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)) +
    labs(x = "Harrell's C-index (95% CI)", y = NULL,
         title = title,
         subtitle = "Dashed = 0.5 (no discrimination)") +
    theme_forest()

  if (nrow(annot_tbl) > 0) {
    annot_tbl$x <- mean(x_lims)
    p <- p + geom_text(
      data = annot_tbl,
      aes(x = x, y = Label, label = Note),
      color = OI_GREY, size = 3, fontface = "italic",
      inherit.aes = FALSE
    )
  }
  p
}

p_le <- build_panel(res, "Lehmann",  lehmann_colors,
                    "Lehmann subtypes")
p_bu <- build_panel(res, "Burstein", burstein_colors,
                    "Burstein subtypes")

panel <- p_le + p_bu + plot_layout(ncol = 2) +
  plot_annotation(
    title = "TNBC-19 discrimination within each TNBC molecular subtype",
    subtitle = sprintf("Full SCAN-B cohort (n = %d), in-sample", nrow(df)),
    theme = theme(plot.title = element_text(face = "bold", size = rel(1.1)),
                  plot.subtitle = element_text(color = "#555555",
                                               size = rel(0.9)))
  )

out_fig <- file.path(FIGURES_DIR, "FigureS_cindex_by_subtype.png")
ggsave(out_fig, panel, width = 11, height = 5.5, dpi = 300)
log_step(sprintf("Wrote %s", out_fig))

cat("\nDone.\n")
