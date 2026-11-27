#!/usr/bin/env Rscript
# ==============================================================================
# Table 1: Patient characteristics across cohorts
# Rationale: demographic and clinical comparison of the cohorts
# Compares SCAN-B, TCGA TNBC IHC, METABRIC TNBC IHC on age, stage, grade,
# nodal status, follow-up, event rate
# ==============================================================================

library(survival)
library(SummarizedExperiment)
library(dplyr, warn.conflicts = FALSE)
library(tibble)

source(file.path(here::here(), "scripts", "_config.R"))

# --- SCAN-B (full TNBC cohort, not split) -----------------------------------

metadata_train <- readRDS(file.path(RESULTS_DIR, "metadata_train.rds"))
metadata_test  <- readRDS(file.path(RESULTS_DIR, "metadata_test.rds"))
scanb <- rbind(metadata_train, metadata_test)

age_col <- "Age..5.year.range..e.g...35.31.35...40.36.40...45.41.45..etc.."

age_scanb <- suppressWarnings(as.numeric(scanb[[age_col]]))
age_scanb <- age_scanb[!is.na(age_scanb)]

# Every percentage uses patients with a known value as denominator. grepl()
# and %in% return FALSE on NA, so missing values are dropped with na.omit()
# before them instead of being counted as a negative category.
scanb_tbl <- tibble(
  Cohort   = "SCAN-B",
  Platform = "RNA-seq (Illumina HiSeq 2000/2500)",
  Endpoint = "Overall survival (all-cause)",
  N        = nrow(scanb),
  Events   = sum(scanb$OS_event, na.rm = TRUE),
  Event_pct = round(100 * mean(scanb$OS_event, na.rm = TRUE), 1),
  Median_FU_days = round(median(scanb$OS_days, na.rm = TRUE)),
  Age_median = if (length(age_scanb) > 0) round(median(age_scanb)) else NA_real_,
  Age_IQR    = if (length(age_scanb) > 0) {
    paste0("[", round(quantile(age_scanb, 0.25)), "-",
           round(quantile(age_scanb, 0.75)), "]")
  } else NA_character_,
  pT1_pct  = round(100 * mean(grepl("^T1", na.omit(scanb$pT))), 1),
  pT2_pct  = round(100 * mean(scanb$pT == "T2", na.rm = TRUE), 1),
  pT3plus_pct = round(100 * mean(na.omit(scanb$pT) %in% c("T3","T4")), 1),
  NHG_high_pct = round(100 * mean(scanb$NHG == 3, na.rm = TRUE), 1),
  LN_positive_pct = round(100 * mean(scanb$LN == 1, na.rm = TRUE), 1)
)

# --- TCGA TNBC IHC ---------------------------------------------------------

se <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_se.rds"))
tcga_ihc <- readRDS(file.path(DATA_DIR, "TCGA", "tcga_brca_ihc.rds"))
tcga_tnbc <- tcga_ihc[tcga_ihc$er_status_by_ihc == "Negative" &
                       tcga_ihc$pr_status_by_ihc == "Negative" &
                       tcga_ihc$her2_status_by_ihc == "Negative", ]
cd <- as.data.frame(colData(se))
cd <- cd[cd$sample_type == "Primary Tumor", ]
cd$patient_short <- substr(cd$patient, 1, 12)
tcga_tnbc$patient_short <- substr(tcga_tnbc$patient_id, 1, 12)
cd <- cd[cd$patient_short %in% tcga_tnbc$patient_short, ]
cd$OS_days <- ifelse(cd$vital_status == "Dead",
                     as.numeric(cd$days_to_death),
                     as.numeric(cd$days_to_last_follow_up))
cd$OS_event <- ifelse(cd$vital_status == "Dead", 1, 0)
cd <- cd[!is.na(cd$OS_days) & !is.na(cd$OS_event) & cd$OS_days > 0, ]

# Age, stage, grade extraction
age_tcga <- cd$age_at_diagnosis / 365.25
stage_tcga <- cd$ajcc_pathologic_stage
pT_tcga <- na.omit(cd$ajcc_pathologic_t)
pN_tcga <- na.omit(cd$ajcc_pathologic_n)

tcga_tbl <- tibble(
  Cohort   = "TCGA TNBC IHC",
  Platform = "RNA-seq (Illumina HiSeq 2000)",
  Endpoint = "Overall survival (all-cause)",
  N        = nrow(cd),
  Events   = sum(cd$OS_event),
  Event_pct = round(100 * mean(cd$OS_event), 1),
  Median_FU_days = round(median(cd$OS_days)),
  Age_median = round(median(age_tcga, na.rm = TRUE)),
  Age_IQR    = paste0("[", round(quantile(age_tcga, 0.25, na.rm = TRUE)), "-",
                      round(quantile(age_tcga, 0.75, na.rm = TRUE)), "]"),
  pT1_pct  = round(100 * mean(grepl("^T1", pT_tcga)), 1),
  pT2_pct  = round(100 * mean(grepl("^T2", pT_tcga)), 1),
  pT3plus_pct = round(100 * mean(grepl("^T[34]", pT_tcga)), 1),
  NHG_high_pct = NA,  # Not consistently available in TCGA clinical
  LN_positive_pct = round(100 * mean(!grepl("N0", pN_tcga)), 1)
)

# --- METABRIC TNBC IHC -----------------------------------------------------

met_clin  <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_clinical.rds"))
met_sclin <- readRDS(file.path(DATA_DIR, "METABRIC", "metabric_sample_clinical.rds"))
met_expr  <- read_metabric_expression()

met_clin <- merge(met_clin,
                  met_sclin[, c("patientId", "PR_STATUS", "HER2_STATUS")],
                  by = "patientId", all.x = TRUE)
met_tnbc <- met_clin %>%
  filter(ER_IHC == "Negative", PR_STATUS == "Negative",
         HER2_STATUS == "Negative")
met_tnbc$OS_MONTHS <- as.numeric(met_tnbc$OS_MONTHS)
met_tnbc$OS_event <- as.integer(
  gsub(".*:(\\w+)", "\\1", met_tnbc$OS_STATUS) == "DECEASED")
met_tnbc$OS_days <- met_tnbc$OS_MONTHS * 30.44
met_tnbc <- met_tnbc[!is.na(met_tnbc$OS_days) &
                     !is.na(met_tnbc$OS_event) & met_tnbc$OS_days > 0, ]
common <- intersect(met_tnbc$patientId, colnames(met_expr))
met_tnbc <- met_tnbc[met_tnbc$patientId %in% common, ]

# METABRIC uses age at diagnosis, histologic grade, tumor size
# Add grade, size from sample clinical if present
if ("GRADE" %in% names(met_sclin)) {
  met_tnbc <- merge(met_tnbc, met_sclin[, c("patientId", "GRADE")],
                    by = "patientId", all.x = TRUE)
}
# pT derived from TUMOR_SIZE (mm) with the AJCC size cut-offs: T1 <= 20,
# T2 > 20 and <= 50, T3+ > 50. Size alone cannot identify T4. Missing size
# stays missing.
if ("TUMOR_SIZE" %in% names(met_sclin)) {
  met_tnbc <- merge(met_tnbc, met_sclin[, c("patientId", "TUMOR_SIZE")],
                    by = "patientId", all.x = TRUE)
}
size_met <- if ("TUMOR_SIZE" %in% names(met_tnbc)) {
  suppressWarnings(as.numeric(met_tnbc$TUMOR_SIZE))
} else rep(NA_real_, nrow(met_tnbc))
ln_met <- if ("LYMPH_NODES_EXAMINED_POSITIVE" %in% names(met_tnbc)) {
  suppressWarnings(as.numeric(met_tnbc$LYMPH_NODES_EXAMINED_POSITIVE))
} else rep(NA_real_, nrow(met_tnbc))

age_met <- if ("AGE_AT_DIAGNOSIS" %in% names(met_tnbc)) {
  x <- suppressWarnings(as.numeric(met_tnbc$AGE_AT_DIAGNOSIS))
  x[!is.na(x)]
} else numeric(0)

metabric_tbl <- tibble(
  Cohort   = "METABRIC TNBC IHC",
  Platform = sprintf("Illumina HT-12 v3 microarray (%s genes)",
                     format(nrow(met_expr), big.mark = ",")),
  Endpoint = "Overall survival (all-cause)",
  N        = nrow(met_tnbc),
  Events   = sum(met_tnbc$OS_event),
  Event_pct = round(100 * mean(met_tnbc$OS_event), 1),
  Median_FU_days = round(median(met_tnbc$OS_days)),
  Age_median = if (length(age_met) > 0) round(median(age_met)) else NA_real_,
  Age_IQR    = if (length(age_met) > 0) {
    paste0("[", round(quantile(age_met, 0.25)), "-",
           round(quantile(age_met, 0.75)), "]")
  } else NA_character_,
  pT1_pct  = round(100 * mean(size_met <= 20, na.rm = TRUE), 1),
  pT2_pct  = round(100 * mean(size_met > 20 & size_met <= 50, na.rm = TRUE), 1),
  pT3plus_pct = round(100 * mean(size_met > 50, na.rm = TRUE), 1),
  NHG_high_pct = if ("GRADE" %in% names(met_tnbc)) {
    round(100 * mean(met_tnbc$GRADE == 3, na.rm = TRUE), 1)
  } else NA,
  # Numeric comparison: the column is stored as character
  LN_positive_pct = round(100 * mean(ln_met > 0, na.rm = TRUE), 1)
)

# --- Combine and print ------------------------------------------------------

table1 <- bind_rows(scanb_tbl, tcga_tbl, metabric_tbl)
cat("=== Table 1: Patient characteristics ===\n\n")
print(table1 %>% as.data.frame(), right = FALSE)

saveRDS(table1, file.path(RESULTS_DIR, "table1_clinical.rds"))
write.table(table1, file.path(RESULTS_DIR, "table1_clinical.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --- Treatment info (SCAN-B only, others often unavailable) -----------------

cat("\n=== SCAN-B treatment distribution ===\n")
if ("TreatGroup" %in% names(scanb)) {
  tg <- table(scanb$TreatGroup, useNA = "ifany")
  cat("TreatGroup:\n")
  print(tg)
  tg_known <- na.omit(scanb$TreatGroup)
  cat(sprintf("Chemotherapy: %.1f%% (%d/%d)\n",
              100 * mean(grepl("Chemo", tg_known)),
              sum(grepl("Chemo", tg_known)), length(tg_known)))
}

cat("\nDone.\n")
