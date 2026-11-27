#!/usr/bin/env Rscript
# ==============================================================================
# Canonical gene lists and published coefficients for signatures used in this
# paper. Single source of truth -- sourced by pipeline.R, benchmark_fair.R,
# and any downstream script that needs competitor gene sets.
#
# All symbols in current HGNC nomenclature. Obsolete aliases (e.g., STK15,
# SURVIVIN, CTSL2, GUS) are NOT used anywhere in this paper.
# ==============================================================================

# --- General breast cancer -------------------------------------------------

PAM50 <- c("ACTR3B","ANLN","BAG1","BCL2","BIRC5","BLVRA","CCNB1","CCNE1",
  "CDC20","CDC6","CDH3","CENPF","CEP55","CXXC5","EGFR","ERBB2","ESR1","EXO1",
  "FGFR4","FOXA1","FOXC1","GPR160","GRB7","KIF2C","KRT14","KRT17","KRT5","MAPT",
  "MDM2","MELK","MIA","MKI67","MLPH","MMP11","MYBL2","MYC","NAT1","NDC80","NUF2",
  "ORC6","PGR","PHGDH","PTTG1","RRM2","SFRP1","SLC39A6","TMEM45B","TYMS",
  "UBE2C","UBE2T")

# OncotypeDX Recurrence Score (Paik et al., NEJM 2004). 21 genes total:
# 16 cancer-related + 5 housekeeping. HGNC symbols current.
# Cancer genes (proliferation, invasion, HER2, estrogen, GSTM1, BAG1, CD68):
ONCOTYPEDX_CANCER <- c(
  # Proliferation group
  "MKI67", "AURKA", "BIRC5", "CCNB1", "MYBL2",
  # HER2 group
  "GRB7", "ERBB2",
  # Estrogen group
  "ESR1", "PGR", "BCL2", "SCUBE2",
  # Invasion group
  "MMP11", "CTSV",   # CTSV = legacy CTSL2
  # Other
  "GSTM1", "CD68", "BAG1")
# Housekeeping (used as reference for the RS formula, not for PC1/MeanZ):
ONCOTYPEDX_HOUSEKEEPING <- c("ACTB", "GAPDH", "RPLP0", "GUSB", "TFRC")
# Full set used when evaluating the signature gene set as a whole:
ONCOTYPEDX <- c(ONCOTYPEDX_CANCER, ONCOTYPEDX_HOUSEKEEPING)

MAMMAPRINT <- c("BBC3","EGLN1","ESM1","SCUBE2","WISP1","CCNE2","TGFB3",
  "IGFBP5","FLT1","DIAPH3","CDC42BPA","STK32B","GNAZ","EXT1",
  "FGF18","RASSF7","CENPA","ECI2","MELK","GPR180","MMP9",
  "GPR126","RTN4RL1","ALDH4A1","PITRM1","QSOX2","UCHL5",
  "SERF1A","DCK","TSPYL5")

# --- TNBC-specific signatures, 2020-2022 (also in pipeline.R) --------------
# Chen Y et al. Ann Transl Med 2022. PMID 36388802. doi:10.21037/atm-22-1931.
# Trained TCGA-BRCA + FUSCC-TNBC. Published formula:
#   risk = 0.1944*HCAR1 + 0.0999*ORM2 + 0.0365*TMCC2
#        - 0.1338*ERICH3 - 0.0231*KRT83 - 0.0128*FABP7
CHEN2022_6 <- c("HCAR1","ORM2","TMCC2","ERICH3","KRT83","FABP7")
CHEN2022_6_BETAS <- c(HCAR1 = 0.1944, ORM2 = 0.0999, TMCC2 = 0.0365,
                      ERICH3 = -0.1338, KRT83 = -0.0231, FABP7 = -0.0128)

# Liu J et al. Transl Cancer Res 2022. doi:10.21037/tcr-21-1455.
# Trained TCGA. Key Yang_3, label "Liu 2022" in SIGNATURE_LABELS.
YANG_3 <- c("PDCD1","PDCD1LG2","KIR3DL2")
# Alsaleem MA et al. Mod Pathol 2020. doi:10.1038/s41379-020-0563-7.
# Trained on the Nottingham series. Key Keenan_2, label "Alsaleem 2020" in
# SIGNATURE_LABELS.
KEENAN_2 <- c("ACSM4","SPDYC")

# --- Signatures published 2022-2024 (TNBC-specific, and Conte 2024) --------
# Wu X et al. Front Oncol 2022. doi:10.3389/fonc.2022.896927. Trained TCGA.
WU2022_FERROPTOSIS <- c("IFNG","GABARAPL1","FH","BRD4","TFAP2C","MT1G","WIPI1",
  "FADS2","SLC2A12","NRAS","DUOX1","HSF1","CISD1","SLC1A5","SLC2A8")

# Pu S et al. Front Immunol 2022. doi:10.3389/fimmu.2022.964118. Trained TCGA.
PU2022_NECROPTOSIS <- c("TPSG1","KRT6A","GPR19","EIF4EBP1","TLE1","SLC4A7","ESPN")

# Zhu B et al. Front Genet 2022. doi:10.3389/fgene.2022.1022236. Trained TCGA.
ZHU2022_CUPROPTOSIS <- c("PTPRN2","SCARB1","SLC37A2","YES1","LY6D","NOTCH3")

# Zhang Y et al. Adv Ther 2023. doi:10.1007/s12325-023-02577-z. Trained TCGA.
ZHANG2023_EMT <- c("HOOK1","PEG10","BOP1","GLIPR2","P2RY2","CCND2","IRS2",
  "ITGB3","CCL25","CEACAM5","CEACAM1","PMEPA1","HMOX1")

# Gul S et al. Sci Data 2023. doi:10.1038/s41597-023-02709-8. Trained
# TCGA+METABRIC. Key Xu2023_stemness, label "Gul 2023" in SIGNATURE_LABELS.
XU2023_STEMNESS <- c("BMP4","CCBE1","CELSR3","CT83","CXCL11","EGR2","GLDC",
  "GPRC5C","TRO","STMN2","SCGB2A2","RUNDC3B","PROS1","PCDHGA3","IL1RL1",
  "UGT2B11")

# Song XQ et al. Transl Cancer Res 2024. doi:10.21037/tcr-23-1554. FUSCC.
SONG2024_IMMUNE <- c("TDO2","CHIT1","CARMIL2","HLA-C","ADIRF","C19orf33","CA8",
  "AHNAK2","RHOV","OPLAH","THEM6","NEBL")

# Sato K et al. Cancer Genomics Proteomics 2024. doi:10.21873/cgp.20450.
# Trained METABRIC-TNBC, val GSE96058.
SATO2024_IMMUNE_REC <- c("AKNA","ARHGAP30","CA9","CD3D","CD3G","CD6","CXCR6",
  "CYSLTR1","DOCK10","ENO1","FLT3LG","IFNG","IL2RB","LPXN","PRKCB","PVRIG",
  "RASSF5","STAT4")

# Conte B et al. eBioMedicine 2024;102:105043. doi:10.1016/j.ebiom.2024.105043.
# 14-gene B-cell immune signature (the IGG module of HER2DX), derived on 550
# node-negative tumours (Fan 2011, microarray) and validated in TNBC. IGL is a
# locus symbol, not a gene: it is kept verbatim (no alias such as IGLL5), so it
# is never mappable. Scored with its published algorithm, see
# SIGNATURE_PUBLISHED_ALGORITHM below.
CONTE2024_IGG <- c("IL2RG","CD27","TNFRSF17","PIM2","POU2AF1","CD79A","JCHAIN",
  "IGKC","IGL","IGLV3-25","CXCL8","NTN3","LAX1","HLA-C")

# --- Trained-on cohort map (Fair column of the benchmark) ------------------
SIGNATURE_TRAINED_ON <- list(
  # TNBC_19 is trained on SCAN-B train, so the Fair rule of benchmark_fair.R
  # does not flag the held-out SCAN-B test
  TNBC_19            = "SCAN-B_train",
  PAM50               = "Multi-cohort",
  OncotypeDX          = "Multi-cohort",
  Chen2022_6gene      = "TCGA",
  Yang_3              = "TCGA",
  Keenan_2            = "Nottingham",
  Wu2022_ferroptosis  = "TCGA",
  # Pu 2022 trains on a pooled TCGA-BRCA + GEO set (GSE39004, GSE58812,
  # GSE10886, GSE97342), none of which is an evaluation cohort here.
  Pu2022_necroptosis  = "TCGA+GEO",
  Zhu2022_cuproptosis = "TCGA",
  Zhang2023_EMT       = "TCGA",
  Xu2023_stemness     = "TCGA+METABRIC",
  Song2024_immune     = "FUSCC",
  # Sato 2024 keeps only the genes significant in BOTH METABRIC and
  # GSE96058. GSE96058 is the SCAN-B RNA-seq deposit (Brueffer 2018), so
  # SCAN-B data filtered its gene list and a SCAN-B comparison is not
  # independent.
  Sato2024_immuneRec  = "METABRIC+SCAN-B",
  # Conte 2024 derives nothing on our cohorts: the IGG module comes from
  # Fan 2011. Its earlier validation in SCAN-B, TCGA and METABRIC is recorded
  # in SIGNATURE_PREVIOUSLY_EVALUATED_IN, not here.
  Conte2024_IGG       = "Fan2011"
)

# --- Cohorts in which a signature was previously evaluated -----------------
# Footnote annotation only, never used by the Fair flag: validating a frozen
# signature on a cohort neither derives nor filters its genes there, so the
# comparison stays independent, but the overlap is disclosed. Conte 2024
# pooled seven TNBC studies, among them SCAN-B, TCGA-BRCA and METABRIC.
SIGNATURE_PREVIOUSLY_EVALUATED_IN <- list(
  Conte2024_IGG = c("SCAN-B", "TCGA", "METABRIC")
)

# --- Published scoring algorithms ------------------------------------------
# Signatures without per-gene coefficients whose authors fixed a scoring rule
# and its direction. They are scored with that rule (Method = "Published") in
# the published direction, with no post hoc orientation, the same treatment as
# published coefficients (eval_risk(orient = FALSE)). `direction` turns the
# published score into a risk score (higher = worse).
SIGNATURE_PUBLISHED_ALGORITHM <- list(
  # Mean of the within-cohort z-scores of the available genes. Higher IGG =
  # better prognosis, so the risk score is minus the mean z.
  Conte2024_IGG = list(score = "MeanZ", direction = -1)
)

# --- Publication display labels --------------------------------------------
# Keys are identifiers only. The published label of each signature is in
# SIGNATURE_LABELS. Never print a raw key in a figure or table, resolve it
# with sig_label().
SIGNATURE_LABELS <- c(
  TNBC_19             = "TNBC-19",
  PAM50               = "PAM50",
  OncotypeDX          = "OncotypeDX",
  Chen2022_6gene      = "Chen 2022",
  Yang_3              = "Liu 2022",
  Keenan_2            = "Alsaleem 2020",
  Wu2022_ferroptosis  = "Wu 2022",
  Pu2022_necroptosis  = "Pu 2022",
  Zhu2022_cuproptosis = "Zhu 2022",
  Zhang2023_EMT       = "Zhang 2023",
  Xu2023_stemness     = "Gul 2023",
  Song2024_immune     = "Song 2024",
  Sato2024_immuneRec  = "Sato 2024",
  Conte2024_IGG       = "Conte 2024"
)

sig_label <- function(x) ifelse(x %in% names(SIGNATURE_LABELS),
                                SIGNATURE_LABELS[x], x)
