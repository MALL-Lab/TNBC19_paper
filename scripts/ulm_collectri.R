#!/usr/bin/env Rscript
# ==============================================================================
# TF activity inference with decoupleR + CollecTRI
# Connects LASSO-Cox 19-gene signature with TF-level regulation in SCAN-B
#
# Writes the TF activity matrix and the TF tables to results/. The
# supplementary figure of the top TFs associated with OS is drawn from
# results/tf_univariate_cox.tsv by figure_tf_activity_survival.R.
# ==============================================================================

source(file.path(here::here(), "scripts", "_config.R"))

library(decoupleR)
library(survival)
library(dplyr, warn.conflicts = FALSE)
library(org.Hs.eg.db)

MIN_REGULON <- 5
FDR_CUT     <- 0.05

# --- Load existing pipeline outputs ------------------------------------------

lasso_signature <- readRDS(file.path(RESULTS_DIR, "lasso_signature.rds"))
lasso_coef      <- readRDS(file.path(RESULTS_DIR, "lasso_coefficients.rds"))
counts_train    <- readRDS(file.path(RESULTS_DIR, "counts_train_full.rds"))
counts_test     <- readRDS(file.path(RESULTS_DIR, "counts_test_full.rds"))
metadata_train  <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test   <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))

cat(sprintf("Signature: %d genes\n", nrow(lasso_signature)))
cat(sprintf("Train: %d samples x %d genes\n", nrow(counts_train), ncol(counts_train)))
cat(sprintf("Test:  %d samples x %d genes\n", nrow(counts_test), ncol(counts_test)))

# --- Prepare expression matrix (train + test, gene SYMBOL rows) --------------

counts_all <- rbind(counts_train, counts_test)
metadata_all <- rbind(metadata_train, metadata_test)

# counts_all: samples x genes, colnames are Ensembl IDs
ens_no_ver <- sub("\\..*$", "", colnames(counts_all))
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = ens_no_ver,
                                 columns = c("ENSEMBL", "SYMBOL"),
                                 keytype = "ENSEMBL")
mapping <- mapping[!is.na(mapping$SYMBOL) & !duplicated(mapping$ENSEMBL), ]

sym <- mapping$SYMBOL[match(ens_no_ver, mapping$ENSEMBL)]
keep <- !is.na(sym) & !duplicated(sym)
expr <- t(as.matrix(counts_all[, keep]))
rownames(expr) <- sym[keep]

cat(sprintf("Expression matrix for ULM: %d genes x %d samples\n",
            nrow(expr), ncol(expr)))

# --- Load CollecTRI (frozen snapshot, never downloaded live) -----------------

net <- load_collectri_snapshot()
cat(sprintf("CollecTRI: %d interactions, %d TFs, %d targets\n",
            nrow(net), length(unique(net$source)),
            length(unique(net$target))))

# --- Run ULM -----------------------------------------------------------------

tf_activity <- run_ulm(
  mat     = expr,
  net     = net,
  .source = "source",
  .target = "target",
  .mor    = "mor",
  minsize = MIN_REGULON
)

tf_mat <- tf_activity %>%
  filter(statistic == "ulm") %>%
  tidyr::pivot_wider(id_cols = source, names_from = condition,
                     values_from = score) %>%
  tibble::column_to_rownames("source") %>%
  as.matrix()

cat(sprintf("ULM: %d TFs scored across %d samples\n",
            nrow(tf_mat), ncol(tf_mat)))

# --- Risk score per patient (LASSO-Cox betas) --------------------------------

betas <- lasso_coef
names(betas) <- lasso_signature$SYMBOL[
  match(sub("\\..*", "", names(betas)), lasso_signature$ENSEMBL)]
betas <- betas[!is.na(names(betas))]

# Scale the signature genes with the training centre and SD (as in pipeline.R)
train_scaling <- readRDS(file.path(RESULTS_DIR, "lasso_train_scaling.rds"))

colnames(counts_all) <- sub("\\..*", "", colnames(counts_all))
sig_expr <- counts_all[, lasso_signature$ENSEMBL]
colnames(sig_expr) <- lasso_signature$SYMBOL

sig_expr_scaled <- scale(sig_expr,
                         center = train_scaling$center,
                         scale  = train_scaling$scale)

risk_score <- as.numeric(sig_expr_scaled[, names(betas)] %*% betas)
names(risk_score) <- rownames(sig_expr_scaled)

# --- Correlation TF activity vs risk score -----------------------------------

common <- intersect(colnames(tf_mat), names(risk_score))
tf_mat <- tf_mat[, common]
risk_score <- risk_score[common]

tf_cor <- data.frame(
  TF  = rownames(tf_mat),
  rho = apply(tf_mat, 1, function(x) cor(x, risk_score, method = "spearman")),
  p   = apply(tf_mat, 1, function(x) {
    suppressWarnings(cor.test(x, risk_score, method = "spearman")$p.value)
  })
)
tf_cor$p_adj <- p.adjust(tf_cor$p, method = "BH")
tf_cor <- tf_cor %>% arrange(p_adj)

cat(sprintf("\nTFs correlated with risk score (FDR < %.2f): %d\n",
            FDR_CUT, sum(tf_cor$p_adj < FDR_CUT, na.rm = TRUE)))
cat("Top 15 TFs:\n")
print(head(tf_cor, 15))

# --- Univariate Cox per TF ---------------------------------------------------

surv_df <- data.frame(
  patient  = names(risk_score),
  OS_days  = metadata_all$OS_days[match(names(risk_score),
                                        metadata_all$GEX.assay)],
  OS_event = metadata_all$OS_event[match(names(risk_score),
                                         metadata_all$GEX.assay)]
)
surv_df <- surv_df[!is.na(surv_df$OS_days) & !is.na(surv_df$OS_event) &
                   surv_df$OS_days > 0, ]

# Match samples in tf_mat with surv_df
sample_ids <- intersect(colnames(tf_mat), surv_df$patient)
surv_df <- surv_df[surv_df$patient %in% sample_ids, ]
surv_df <- surv_df[match(sample_ids, surv_df$patient), ]
tf_mat_surv <- tf_mat[, sample_ids]

cat(sprintf("\nSamples for Cox: %d (events: %d)\n",
            nrow(surv_df), sum(surv_df$OS_event)))

tf_cox_list <- lapply(rownames(tf_mat_surv), function(tf) {
  act <- tf_mat_surv[tf, ]
  ok <- !is.na(act)
  if (sum(ok) < 20) return(NULL)
  fit <- tryCatch(
    coxph(Surv(surv_df$OS_days[ok], surv_df$OS_event[ok]) ~ act[ok]),
    error = function(e) NULL)
  if (is.null(fit) || length(coef(fit)) == 0) return(NULL)
  s <- summary(fit)
  data.frame(TF      = tf,
             HR      = s$coefficients[1, "exp(coef)"],
             CI_low  = s$conf.int[1, "lower .95"],
             CI_up   = s$conf.int[1, "upper .95"],
             p_value = s$coefficients[1, "Pr(>|z|)"])
})
tf_cox_list <- tf_cox_list[!sapply(tf_cox_list, is.null)]
tf_cox <- do.call(rbind, tf_cox_list)
tf_cox$p_adj <- p.adjust(tf_cox$p_value, method = "BH")
tf_cox <- tf_cox %>% arrange(p_adj)

cat(sprintf("\nTFs associated with OS by univariate Cox (FDR < %.2f): %d\n",
            FDR_CUT, sum(tf_cox$p_adj < FDR_CUT, na.rm = TRUE)))
cat("Top 15 TFs (Cox):\n")
print(head(tf_cox, 15))

# --- Overlap TFs with signature ----------------------------------------------

signature_tfs <- intersect(lasso_signature$SYMBOL, unique(net$source))
cat(sprintf("\nSignature genes that are TFs in CollecTRI: %s\n",
            ifelse(length(signature_tfs) > 0,
                   paste(signature_tfs, collapse = ", "), "(none)")))

if (length(signature_tfs) > 0) {
  for (tf in signature_tfs) {
    targets <- net %>% filter(source == tf) %>% pull(target)
    overlap <- intersect(targets, lasso_signature$SYMBOL)
    cat(sprintf("  %s: %d targets in CollecTRI, %d in signature (%s)\n",
                tf, length(targets), length(overlap),
                ifelse(length(overlap) > 0, paste(overlap, collapse = ", "),
                       "none")))
  }
}

# --- Save results ------------------------------------------------------------

saveRDS(tf_activity, file.path(RESULTS_DIR, "tf_activity_ulm.rds"))
saveRDS(tf_mat,      file.path(RESULTS_DIR, "tf_activity_matrix.rds"))
saveRDS(tf_cor,      file.path(RESULTS_DIR, "tf_risk_correlation.rds"))
saveRDS(tf_cox,      file.path(RESULTS_DIR, "tf_univariate_cox.rds"))

write.table(tf_cor, file.path(RESULTS_DIR, "tf_risk_correlation.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(tf_cox, file.path(RESULTS_DIR, "tf_univariate_cox.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("\nDone.\n")
