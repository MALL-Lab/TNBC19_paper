#!/usr/bin/env Rscript
# ==============================================================================
# Immune infiltration analysis
# Rationale: relate the risk score to immune infiltration estimated from
# expression. Uses ssGSEA on ten immune gene sets (eight abridged from
# Bindea et al. 2013, see below) to estimate infiltration scores per
# patient, then correlates them with the TNBC-19 risk score
# ==============================================================================

library(GSVA)
library(survival)
library(SummarizedExperiment)
library(org.Hs.eg.db)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(patchwork)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")

OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_PURPLE <- "#CC79A7"
OI_GREY   <- "#999999"

theme_tnbc <- function(base_size = 11) {
  theme_minimal(base_size = base_size) %+replace%
    theme(text = element_text(color = "#000000"),
          axis.text = element_text(color = "#555555"),
          axis.title = element_text(face = "bold"),
          panel.grid.minor = element_blank(),
          legend.position = "bottom", legend.title = element_blank(),
          plot.title = element_text(face = "bold", hjust = 0,
                                    size = rel(1.1)))
}

# --- Immune gene sets ---------------------------------------------------------
# Eight cell-type sets abridged from Bindea et al. Immunity 2013 (24 cell
# types) and adapted to TNBC, plus two functional sets (interferon, T-cell
# exhaustion) curated for this study.

immune_gene_sets <- list(
  CD8_Tcells = c("CD8A","CD8B","GZMA","GZMB","PRF1","GNLY","IFNG","TNF"),
  Cytotoxic  = c("GZMA","GZMB","PRF1","GNLY","NKG7","GZMH","KLRD1"),
  TILs_general = c("CD3D","CD3E","CD3G","TRAT1","CD2","CD8A","CD4",
                   "CD19","MS4A1","CD79A","CD79B"),
  Tregs      = c("FOXP3","IL2RA","CTLA4","TNFRSF18","IKZF2"),
  Th1        = c("TBX21","STAT4","IFNG","IL12RB2","IL2"),
  B_cells    = c("CD19","MS4A1","CD79A","CD79B","BANK1","BLK","BLNK"),
  NK_cells   = c("NCR1","KLRD1","KLRK1","NCAM1","FCGR3A","XCL1","XCL2"),
  Macrophages = c("CD68","CD163","CD14","CSF1R","MRC1","MERTK"),
  IFN_signature = c("IFI27","IFI44","IFI44L","IFIT1","IFIT2","IFIT3",
                    "ISG15","MX1","OAS1","OAS2","OAS3","STAT1","STAT2"),
  Exhaustion = c("PDCD1","CTLA4","LAG3","HAVCR2","TIGIT","TOX","EOMES")
)

# --- Compute ssGSEA for one cohort -----------------------------------------

run_ssgsea <- function(expr_matrix_genes_in_rows, cohort_name) {
  cat(sprintf("\n--- %s: ssGSEA on %d genes x %d samples ---\n",
              cohort_name, nrow(expr_matrix_genes_in_rows),
              ncol(expr_matrix_genes_in_rows)))
  param <- ssgseaParam(exprData = expr_matrix_genes_in_rows,
                       geneSets = immune_gene_sets,
                       minSize = 3, maxSize = 500)
  scores <- gsva(param, verbose = FALSE)
  cat(sprintf("  Computed scores: %d cell types x %d samples\n",
              nrow(scores), ncol(scores)))
  scores
}

# --- Load SCAN-B TNBC full expression (symbols in rows) ---------------------

counts_train   <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test    <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coefs     <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
train_scaling   <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

counts_all <- rbind(counts_train, counts_test)
metadata_all <- rbind(metadata_train, metadata_test)
colnames(counts_all) <- sub("\\..*", "", colnames(counts_all))

# Map to SYMBOL
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = colnames(counts_all),
                                 columns = c("ENSEMBL", "SYMBOL"),
                                 keytype = "ENSEMBL")
mapping <- mapping[!is.na(mapping$SYMBOL) & !duplicated(mapping$ENSEMBL), ]
sym <- mapping$SYMBOL[match(colnames(counts_all), mapping$ENSEMBL)]
keep <- !is.na(sym) & !duplicated(sym)
scanb_expr <- t(as.matrix(counts_all[, keep]))
rownames(scanb_expr) <- sym[keep]

scanb_scores <- run_ssgsea(scanb_expr, "SCAN-B TNBC")

# TNBC-19 risk score on full SCAN-B
gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]

sig_expr <- as.matrix(counts_all[, lasso_signature$ENSEMBL])
colnames(sig_expr) <- lasso_signature$SYMBOL
sig_expr <- scale(sig_expr, center = train_scaling$center,
                  scale = train_scaling$scale)
risk_scanb <- as.numeric(sig_expr[, names(gene_betas)] %*% gene_betas)

# --- Correlate immune scores with risk score -------------------------------

common_samples <- intersect(colnames(scanb_scores),
                            metadata_all$GEX.assay)
scanb_scores <- scanb_scores[, common_samples]
risk_scanb <- risk_scanb[match(common_samples, metadata_all$GEX.assay)]

cor_results <- data.frame(
  CellType = rownames(scanb_scores),
  rho      = apply(scanb_scores, 1,
                   function(x) cor(x, risk_scanb, method = "spearman")),
  p        = apply(scanb_scores, 1,
                   function(x) suppressWarnings(
                     cor.test(x, risk_scanb, method = "spearman")$p.value))
)
cor_results$p_adj <- p.adjust(cor_results$p, method = "BH")
cor_results <- cor_results[order(cor_results$p_adj), ]

cat("\n=== SCAN-B: Immune scores vs TNBC-19 risk score ===\n")
print(cor_results)

# --- Survival analysis: univariate Cox for each score -----------------------

os_days <- metadata_all$OS_days[match(common_samples, metadata_all$GEX.assay)]
os_event <- metadata_all$OS_event[match(common_samples, metadata_all$GEX.assay)]
surv <- Surv(os_days, os_event)

surv_results <- do.call(rbind, lapply(rownames(scanb_scores), function(ct) {
  fit <- coxph(surv ~ scanb_scores[ct, ])
  s <- summary(fit)
  data.frame(CellType = ct,
             HR = round(s$coefficients[1, "exp(coef)"], 3),
             CI_lo = round(s$conf.int[1, "lower .95"], 3),
             CI_up = round(s$conf.int[1, "upper .95"], 3),
             p_value = signif(s$coefficients[1, "Pr(>|z|)"], 3))
}))
surv_results$p_adj <- p.adjust(surv_results$p_value, method = "BH")
surv_results <- surv_results[order(surv_results$p_adj), ]

cat("\n=== SCAN-B: Univariate Cox for each immune score ===\n")
print(surv_results)

# --- Multivariable: does TNBC-19 retain significance adjusting for immune? ---

cat("\n=== SCAN-B: TNBC-19 independent of CD8 infiltration? ===\n")

df_full <- data.frame(
  os_days = os_days, os_event = os_event,
  risk = risk_scanb,
  cd8 = as.numeric(scanb_scores["CD8_Tcells", ]),
  cyto = as.numeric(scanb_scores["Cytotoxic", ]),
  til = as.numeric(scanb_scores["TILs_general", ])
)
df_full <- df_full[complete.cases(df_full), ]

mv_models <- list(
  risk_only  = coxph(Surv(os_days, os_event) ~ risk, data = df_full),
  risk_cd8   = coxph(Surv(os_days, os_event) ~ risk + cd8, data = df_full),
  risk_cyto  = coxph(Surv(os_days, os_event) ~ risk + cyto, data = df_full),
  risk_til   = coxph(Surv(os_days, os_event) ~ risk + til, data = df_full),
  risk_all   = coxph(Surv(os_days, os_event) ~ risk + cd8 + cyto + til,
                     data = df_full)
)

for (nm in names(mv_models)) {
  m <- mv_models[[nm]]
  if ("risk" %in% names(coef(m))) {
    rs_hr <- round(exp(coef(m)["risk"]), 2)
    rs_p  <- signif(summary(m)$coefficients["risk", "Pr(>|z|)"], 3)
    cat(sprintf("  %-12s: risk_score HR=%s, p=%s\n", nm, rs_hr, rs_p))
  }
}

# --- Figure: correlation bar plot -------------------------------------------

cor_plot <- cor_results
cor_plot$CellType <- factor(cor_plot$CellType,
                            levels = cor_plot$CellType[order(cor_plot$rho)])
cor_plot$Sig <- ifelse(cor_plot$p_adj < 0.05, "FDR<0.05", "n.s.")

fig_cor <- ggplot(cor_plot, aes(x = rho, y = CellType, fill = Sig)) +
  geom_col() +
  geom_vline(xintercept = 0, color = OI_GREY) +
  scale_fill_manual(values = c("FDR<0.05" = OI_ORANGE, "n.s." = OI_GREY)) +
  labs(x = "Spearman rho with TNBC-19 risk score", y = NULL,
       title = "Immune infiltration vs TNBC-19 risk score (SCAN-B TNBC)",
       subtitle = paste("ssGSEA on ten immune gene sets",
                        "(eight abridged from Bindea et al. 2013)")) +
  theme_tnbc()

ggsave(file.path(FIGURES_DIR, "FigureS_immune_correlation.png"),
       fig_cor, width = 8, height = 5, dpi = 300)

# --- Save -------------------------------------------------------------------

saveRDS(scanb_scores, file.path(RESULTS_DIR, "immune_scores_scanb.rds"))
saveRDS(cor_results,  file.path(RESULTS_DIR, "immune_correlation.rds"))
saveRDS(surv_results, file.path(RESULTS_DIR, "immune_cox_univariate.rds"))
write.table(cor_results, file.path(RESULTS_DIR, "immune_correlation.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(surv_results, file.path(RESULTS_DIR, "immune_cox_univariate.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
