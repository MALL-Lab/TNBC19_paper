#!/usr/bin/env Rscript
# ==============================================================================
# TNBC subtyping: signed z-score marker classifier
# Each sample is classified with
#   - Curated marker panels for the Lehmann 2011 subtypes (24 to 48 up genes)
#   - Signed marker panels for the Burstein 2015 subtypes
#   - score(subtype) = mean z of its up genes minus mean z of its down genes,
#     and each sample takes the highest-scoring subtype
# ==============================================================================

library(survival)
library(org.Hs.eg.db)
library(dplyr, warn.conflicts = FALSE)
library(ggplot2)
library(patchwork)

PROJECT_ROOT <- here::here()
RESULTS_DIR  <- file.path(PROJECT_ROOT, "results")
FIGURES_DIR  <- file.path(PROJECT_ROOT, "figures")

OI_BLUE   <- "#0072B2"
OI_ORANGE <- "#E69F00"
OI_GREEN  <- "#009E73"
OI_PURPLE <- "#CC79A7"
OI_SKY    <- "#56B4E9"
OI_VERMIL <- "#D55E00"
OI_GREY   <- "#999999"
OI_YELLOW <- "#F0E442"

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

# --- Curated Lehmann 2011 subtype gene panels -------------------------------
# Refs:
#   Lehmann et al. 2011 JCI 121:2750
#   Lehmann et al. 2016 PLoS ONE 11:e0157368 (TNBCtype-4 refinement)
# Curated marker panels informed by these papers, not the published
# TNBCtype classifier.
# Direction: "up" = higher in subtype vs others, "down" = lower

lehmann_panels <- list(
  BL1 = list(
    up = c("AURKA","AURKB","BUB1","CCNA2","CCNB1","CCNB2","CDC20","CDC25B",
           "CDK1","CHEK1","E2F1","E2F2","E2F8","EXO1","FANCA","FANCI",
           "FEN1","FOXM1","KIF11","KIF20A","KIF23","KPNA2","MCM2","MCM4",
           "MCM6","MKI67","MYBL2","NDC80","NUF2","PCNA","PKMYT1","PLK1",
           "POLA1","POLE","RAD51","RFC4","RRM2","TOP2A","TPX2","TYMS",
           "UBE2C","UHRF1","WEE1","ZWINT","BRCA1","BRCA2","BLM","RFC5"),
    down = c()
  ),
  BL2 = list(
    up = c("EGFR","MET","IGF1R","KRT5","KRT6A","KRT14","KRT15","KRT16",
           "KRT17","TP63","LAMB3","LAMA3","COL17A1","DST","SERPINB3",
           "SERPINB4","NGFR","S100A2","S100A8","S100A9","PI3","CSTA",
           "PTHLH","IL1RN","AREG","LPAR3"),
    down = c()
  ),
  IM = list(
    up = c("CD8A","CD8B","CD4","CD3D","CD3E","CD3G","CD2","CD5","CD7",
           "GZMA","GZMB","GZMK","PRF1","GNLY","IFNG","STAT1","STAT4",
           "CXCL9","CXCL10","CXCL11","CCL5","CCL4","CCL19","CCR5",
           "CD274","PDCD1","PDCD1LG2","IDO1","IDO2","LAG3","CTLA4",
           "HAVCR2","TIGIT","TRAC","TRBC1","HLA-DRA","HLA-DRB1",
           "HLA-DPA1","HLA-DPB1","HLA-DQA1","HLA-DQB1","CIITA","RFX5"),
    down = c()
  ),
  M = list(
    up = c("TWIST1","TWIST2","SNAI1","SNAI2","VIM","CDH2","FN1","COL1A1",
           "COL1A2","COL3A1","COL5A1","COL5A2","ZEB1","ZEB2","MMP2",
           "MMP9","MMP14","SPARC","POSTN","LOX","LOXL2","TGFB1","TGFB2",
           "TGFBR2","ACTA2","TAGLN","CALD1","MYL9","MYLK","CNN1"),
    down = c("CDH1","EPCAM","KRT8","KRT18","KRT19")
  ),
  MSL = list(
    up = c("BMP2","BMP4","BMP7","ENG","NT5E","THY1","VCAM1","PDGFRB",
           "PDGFRA","ANGPT1","ANGPT2","TEK","VEGFC","TIE1","FGF1","FGF2",
           "NGFR","NES","CD44","ITGA6","ALDH1A1","SOX2","POU5F1","NANOG",
           "KLF4","MYC","PROM1"),
    down = c("MKI67","PCNA","TOP2A")
  ),
  LAR = list(
    up = c("AR","FOXA1","GATA3","ESR2","PGR","KRT18","KRT8","KRT19",
           "MUC1","DHCR24","SPDEF","AGR2","FASN","ACLY","SCD","STARD10",
           "NAT1","XBP1","TFF3","ANPEP","ACP6","CA12","SLC39A6","TBC1D9"),
    down = c()
  )
)

# --- Burstein 2015 subtype marker panels (4 subtypes) -----------------------
# Ref: Burstein et al. 2015 Clin Cancer Res 21:1688
# Curated marker panels informed by the paper, not the published classifier.

burstein_panels <- list(
  LAR  = list(
    up = c("AR","FOXA1","GATA3","KRT18","KRT8","KRT19","MUC1","XBP1",
           "ESR2","PGR","SPDEF","AGR2","FASN","ACLY","SCD","STARD10",
           "NAT1","DHCR24","ERBB3","ERBB4","INPP4B","GRB14"),
    down = c()
  ),
  MES  = list(
    up = c("CAV1","CAV2","FN1","VIM","CDH2","SNAI2","TWIST1","TGFB1",
           "TGFB2","ZEB1","ZEB2","MMP2","MMP9","COL1A1","COL3A1","LOX",
           "SPARC","POSTN","ACTA2","TAGLN","PDGFRB","ENG"),
    down = c("CDH1","KRT18","KRT8","EPCAM")
  ),
  BLIS = list(
    up = c("TOP2A","MKI67","PCNA","AURKA","AURKB","BUB1","RRM2","FOXM1",
           "EZH2","CDK1","MCM2","MCM6","CCNB1","CCNE1","CHEK1","E2F1",
           "E2F2","BRCA1","BRCA2","KIF11","KIF20A"),
    down = c("CD8A","CD4","GZMA","GZMB","PRF1","IFNG","CD274","PDCD1")
  ),
  BLIA = list(
    up = c("CD8A","CD8B","GZMA","GZMB","PRF1","IFNG","STAT1","CXCL9",
           "CXCL10","CCL5","CD274","IDO1","CD3D","CD3E","TBX21","LAG3",
           "CTLA4","HAVCR2","TIGIT","CIITA","HLA-DRA","HLA-DRB1","PDCD1"),
    down = c()
  )
)

# --- Load SCAN-B data -------------------------------------------------------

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

mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = colnames(counts_all),
                                 columns = c("ENSEMBL", "SYMBOL"),
                                 keytype = "ENSEMBL")
mapping <- mapping[!is.na(mapping$SYMBOL) & !duplicated(mapping$ENSEMBL), ]
sym <- mapping$SYMBOL[match(colnames(counts_all), mapping$ENSEMBL)]
keep <- !is.na(sym) & !duplicated(sym)
scanb_expr <- t(as.matrix(counts_all[, keep]))
rownames(scanb_expr) <- sym[keep]

# Z-score per gene (across samples)
scanb_z <- t(scale(t(scanb_expr)))

# --- Signed z-score subtype scoring ----------------------------------------
# score(subtype) = mean(z[up_genes]) - mean(z[down_genes])

compute_signed_scores <- function(expr_z, panels) {
  scores <- matrix(NA_real_, nrow = length(panels), ncol = ncol(expr_z),
                   dimnames = list(names(panels), colnames(expr_z)))
  for (nm in names(panels)) {
    up <- intersect(panels[[nm]]$up, rownames(expr_z))
    dn <- intersect(panels[[nm]]$down, rownames(expr_z))
    if (length(up) < 3) { cat(sprintf("  %s: only %d up genes, skipping\n",
                                      nm, length(up))); next }
    up_score <- colMeans(expr_z[up, , drop = FALSE], na.rm = TRUE)
    dn_score <- if (length(dn) >= 1) {
      colMeans(expr_z[dn, , drop = FALSE], na.rm = TRUE)
    } else 0
    scores[nm, ] <- up_score - dn_score
  }
  scores
}

cat("=== Lehmann subtype scores (signed z-score) ===\n")
le_scores <- compute_signed_scores(scanb_z, lehmann_panels)
cat(sprintf("  %d subtypes x %d samples\n", nrow(le_scores), ncol(le_scores)))
cat("  Gene coverage per subtype (available/total):\n")
for (nm in names(lehmann_panels)) {
  n_up <- length(intersect(lehmann_panels[[nm]]$up, rownames(scanb_z)))
  n_dn <- length(intersect(lehmann_panels[[nm]]$down, rownames(scanb_z)))
  cat(sprintf("    %s: up=%d/%d, down=%d/%d\n", nm, n_up,
              length(lehmann_panels[[nm]]$up), n_dn,
              length(lehmann_panels[[nm]]$down)))
}

cat("\n=== Burstein subtype scores (signed z-score) ===\n")
bu_scores <- compute_signed_scores(scanb_z, burstein_panels)
cat(sprintf("  %d subtypes x %d samples\n", nrow(bu_scores), ncol(bu_scores)))

# --- Assign subtype ---------------------------------------------------------

assign_subtype <- function(scores) {
  st <- apply(scores, 2, function(x) {
    if (all(is.na(x))) return(NA)
    rownames(scores)[which.max(x)]
  })
  factor(st)
}

lehmann_subtype  <- assign_subtype(le_scores)
burstein_subtype <- assign_subtype(bu_scores)

cat("\n=== Subtype distributions ===\n")
cat("Lehmann (signed):\n"); print(table(lehmann_subtype))
cat("\nBurstein (signed):\n"); print(table(burstein_subtype))

# --- Multivariable Cox with the signed-score assignments -------------------

gene_betas <- lasso_coefs[names(lasso_coefs) != "Age"]
names(gene_betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(gene_betas)), lasso_signature$ENSEMBL)]
sig_expr <- as.matrix(counts_all[, lasso_signature$ENSEMBL])
colnames(sig_expr) <- lasso_signature$SYMBOL
sig_expr <- scale(sig_expr, center = train_scaling$center,
                  scale = train_scaling$scale)
risk_score <- as.numeric(sig_expr[, names(gene_betas)] %*% gene_betas)

df <- data.frame(
  sample   = colnames(scanb_expr),
  risk     = risk_score[match(colnames(scanb_expr), metadata_all$GEX.assay)],
  OS_days  = metadata_all$OS_days[match(colnames(scanb_expr), metadata_all$GEX.assay)],
  OS_event = metadata_all$OS_event[match(colnames(scanb_expr), metadata_all$GEX.assay)],
  lehmann  = lehmann_subtype,
  burstein = burstein_subtype
)
df <- df[complete.cases(df), ]

cat(sprintf("\n=== Multivariable Cox (n=%d, events=%d) ===\n",
            nrow(df), sum(df$OS_event)))

surv <- Surv(df$OS_days, df$OS_event)
m_risk   <- coxph(surv ~ risk, data = df)
m_le     <- coxph(surv ~ lehmann, data = df)
m_bu     <- coxph(surv ~ burstein, data = df)
m_rl     <- coxph(surv ~ risk + lehmann, data = df)
m_rb     <- coxph(surv ~ risk + burstein, data = df)

eval_mod <- function(m, nm) {
  conc <- survival::concordance(m)
  data.frame(Model = nm, C = round(conc$concordance, 3),
             AIC = round(AIC(m), 1))
}
mv <- do.call(rbind, list(
  eval_mod(m_risk, "risk only"),
  eval_mod(m_le,   "Lehmann signed only"),
  eval_mod(m_bu,   "Burstein signed only"),
  eval_mod(m_rl,   "risk + Lehmann signed"),
  eval_mod(m_rb,   "risk + Burstein signed")
))
print(mv)

cat("\nHR risk in multivariable models (signed classifier):\n")
for (nm in c("risk only", "risk + Lehmann signed", "risk + Burstein signed")) {
  m <- list("risk only" = m_risk,
            "risk + Lehmann signed" = m_rl,
            "risk + Burstein signed" = m_rb)[[nm]]
  s <- summary(m)
  cat(sprintf("  %-28s: HR=%.2f [%.2f-%.2f], p=%.2e\n",
              nm, s$conf.int["risk", "exp(coef)"],
              s$conf.int["risk", "lower .95"],
              s$conf.int["risk", "upper .95"],
              s$coefficients["risk", "Pr(>|z|)"]))
}

# --- Figure -----------------------------------------------------------------

fig_le <- ggplot(df, aes(x = lehmann, y = risk, fill = lehmann)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c(BL1 = OI_BLUE, BL2 = OI_SKY,
                               IM = OI_GREEN, M = OI_VERMIL,
                               MSL = OI_PURPLE, LAR = OI_YELLOW)) +
  labs(x = NULL, y = "TNBC-19 risk score",
       title = "Lehmann signed-score classifier",
       subtitle = "Signed z-score marker classifier") +
  theme_tnbc() + theme(legend.position = "none")

fig_bu <- ggplot(df, aes(x = burstein, y = risk, fill = burstein)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c(LAR = OI_YELLOW, MES = OI_VERMIL,
                               BLIS = OI_BLUE, BLIA = OI_GREEN)) +
  labs(x = NULL, y = "TNBC-19 risk score",
       title = "Burstein signed-score classifier",
       subtitle = "Signed z-score marker classifier") +
  theme_tnbc() + theme(legend.position = "none")

panel <- fig_le + fig_bu + plot_layout(ncol = 2)
ggsave(file.path(FIGURES_DIR, "FigureS_tnbc_subtypes_signed.png"),
       panel, width = 10, height = 5, dpi = 300)

# --- Save -------------------------------------------------------------------

saveRDS(df, file.path(RESULTS_DIR, "tnbc_subtypes_signed.rds"))
saveRDS(mv, file.path(RESULTS_DIR, "subtype_multivariable_signed.rds"))
write.table(df[, c("sample", "risk", "lehmann", "burstein")],
            file.path(RESULTS_DIR, "tnbc_subtypes_signed.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(mv, file.path(RESULTS_DIR, "subtype_multivariable_signed.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
