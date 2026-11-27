# Data preparation (TNBC-19)

These scripts regenerate the public inputs that the paper reads from `data/`.
The analysis scripts never call them. They document where each file comes
from and rebuild it when needed.

`data/` may be a link to a folder shared with other analyses. The TCGA and
METABRIC scripts therefore protect the data folder, which is `data/` or
`TNBC19_DATA_DIR` when it is set, in three ways:

- `--out` is required. No script has a default output folder.
- An existing output (the `.rds` or its provenance file) is never replaced
  unless `--force` is given.
- A folder inside the data folder is refused, whether it is reached through
  the link, through the folder the link points to or through a relative
  path. `--allow-data-dir` allows `--out` (or `--cache`) inside the data
  folder. Without it the folder is refused with or without `--force`.

The intended workflow is to write into a scratch folder, compare with the file
in `data/`, and copy by hand. To replace a file in `data/` on purpose, add
`--out data/<cohort> --force --allow-data-dir`.

## Common behaviour

- Run them with `Rscript` from any folder. The repository root is found from
  the script path, so the script has to stay in
  `scripts/data_prep/`. The command lines below are
  written from the repository root.
- They do not source `_config.R`, which creates `results/` and `figures/`
  when sourced. All the checks on arguments and existing outputs run before
  any package is loaded, any request is sent or anything is written.
- `download_collectri.R` is the exception to the two points above and to the
  protection of `data/`: it sources `_config.R`, finds the root with
  `here::here()` (run it with the working directory inside the repository),
  takes only `--out` and `--force`, and its output replaces no input under
  `data/` (see its header).
- The TCGA and METABRIC scripts write next to every output `<file>` a
  `<file>.provenance.txt` with the date, the source and its data release or
  server version, the query or endpoints, the R and package versions, the
  script path, the script sha256, the git commit (and whether the script
  differs from it), the command line, and the md5 and sha256 of the output
  (`download_tcga_brca.R` also records its size).
- In these files the script sha256 is computed with LF line endings, so it
  equals `git show <commit>:<script path> | sha256sum` on Windows and on
  Linux.
- `download_collectri.R` writes `collectri_human.rds.provenance.txt` with the
  date, the endpoint, the server, the rule, the sha256 of the raw table and
  of the output, the comparison with the snapshot, the script path, the
  sha256 of the script as it is on disk, and the R and package versions.
- An `.rds` file stores the R version in its header. Byte-identical outputs
  need R 4.5.2, the version of the verified runs. With another R version,
  compare with `identical(readRDS(new), readRDS(old))`.
- Verified on Windows 11 with R 4.5.2 on 2026-10-25 and 2026-10-26, GDC Data
  Release 46.0 and cBioPortal v7.2.0. The TCGA SummarizedExperiment and
  METABRIC hashes below come from the full runs of 2026-10-25.

| Data file read by the paper | Script | Source |
|---|---|---|
| `data/TCGA/tcga_brca_se.rds` | `download_tcga_brca.R` | GDC, TCGA-BRCA STAR - Counts |
| `data/TCGA/tcga_brca_ihc.rds` | `tcga_brca_ihc.R` | GDC, TCGA-BRCA BCR clinical XML |
| `data/METABRIC/metabric_clinical.rds` | `download_metabric.R` | cBioPortal `brca_metabric` |
| `data/METABRIC/metabric_sample_clinical.rds` | `download_metabric.R` | cBioPortal `brca_metabric` |
| `data/METABRIC/metabric_expression_full.rds` | `download_metabric.R` | cBioPortal `brca_metabric_mrna` |
| `prior_knowledge/collectri_human_2026-08-05.rds` | `download_collectri.R` | OmniPath, CollecTRI |
| SCAN-B, FUSCC-TNBC and Wang 2024 files | none, manual download | Mendeley, figshare, Zenodo, journals |

## download_tcga_brca.R

Builds the TCGA-BRCA RNA-seq SummarizedExperiment (STAR - Counts, 60,660 genes
x 1,231 aliquots, six assays) with the procedure that produced the paper's
file: `GDCquery`, download from the GDC API and the STAR branch of
`GDCprepare`.

```bash
Rscript scripts/data_prep/download_tcga_brca.R \
  --out <scratch>/tcga --cache <scratch>/gdc_cache
```

Options: `--column-order <file>` or `--gdc-order`, `--force`,
`--allow-data-dir`.

**Column order.** The paper's file keeps the column order the GDC API returned
for Data Release 45.0. In Data Release 46.0 the API returns another order,
and the Release 45.0 order cannot be rebuilt from it. The order changes no
value, but the seeded bootstraps resample patients by position
(`survival_metrics.R`, `benchmark_paired.R`, `benchmark_conte.R`), so the
TCGA bootstrap CIs change with it: bootstrap median C-index 0.642 [0.494,
0.779] with the paper's order and 0.639 [0.499, 0.772] with the Data Release
46.0 order. The C-index of the whole cohort (0.638) does not change.
The script therefore puts the columns in the order of
`tcga_brca_se_column_order.txt` by default. That file lists the 1,231
barcodes of the paper's file in their order (sha256 with LF line endings
`edee3a89aaa63763ee29269a4dab827ad3daceeaa370e1367fadb437b6616962`).
`--gdc-order` keeps the API order instead and does not reproduce the paper.

**Windows.** The TCGAbiolinks cache layout adds about 180 characters to every
path and breaks when long paths are disabled (limit 260). The script stores
the files as `<cache>/<file_id>/<file_name>` (the gdc-client layout), uses the
8.3 short name of the cache, and stops if a path would still exceed the
limit. It calls the internal TCGAbiolinks 2.38.0 functions that `GDCdownload`
and `GDCprepare` use (`getManifest`, `GDCdownload.by.chunk`,
`readTranscriptomeProfiling`). Each chunk of 50 files is downloaded on its
own, the files still missing are retried in chunks of 10 and then 1 (the GDC
sometimes streams a truncated tarball), and the md5 of every file is checked
against the GDC manifest before reading.

**Resources.** About 5.3 GB of disk for the cache (1,231 files,
5,223,473,855 bytes), 0.8 GB for the output and about 14 GB of RAM for the
preparation step (peak working set 13.3 GiB measured on Windows). Download
time depends on the GDC: about 30 min in the verified run (1,000 files in
24 min). Preparation takes 6 to 9 min and saving 3 min. With a full cache
the whole run takes about 10 min.

**Expected hashes.**

| File | Bytes | md5 | sha256 |
|---|---|---|---|
| Paper's file, GDC Data Release 45.0 (2026-03-23) | 760,520,690 | `859fc983852e3ff24a0275e8eaf6208f` | `ef846563f3aa2d77be7b219d190ce6dd690cd4bfc27cc4bb58a538767a1c01de` |
| Rebuilt 2026-10-25, Data Release 46.0, default column order | 760,522,746 | `eb7097804c4283f5288e260c49148b12` | `c5f9065f92bb3ef65020953277f791ac63c8ff74a81328969d3c52befa24e46f` |

The GDC manifest of the rebuild (sorted `file_id<TAB>md5sum` lines) has
sha256 `297c3a52e4dcb9a897481824b23d2d7193073beb3fd580f055251d0333aa1968`.

**Equivalence with the paper's file.** The Data Release 46.0 rebuild is
identical bit for bit to the Data Release 45.0 file in the six assays
(74,672,460 cells each), in row names, `rowData` and `rowRanges`, and in the
1,231 samples. The `colData` columns the paper reads (`sample_type`,
`patient`, `vital_status`, `days_to_death`, `days_to_last_follow_up`,
`age_at_diagnosis`, `ajcc_pathologic_stage`, `ajcc_pathologic_t`,
`ajcc_pathologic_n`) are identical in every sample. The TNBC cohort of
`pipeline.R` comes out with n = 115 and 18 events, the same barcodes and an
identical `tcga_expr` matrix, and the TCGA row of `results/bootstrap_cindex.tsv`
is reproduced (median 0.642, mean 0.641, CI [0.494, 0.779], SD 0.0726). The
md5 differs because of columns the paper does not read: `gender` is gone in Release 46.0
(`sex_at_birth` is identical), `treatments` changed in 15 samples through
clinical updates, `disease_type` lists the same elements in another order,
and `metadata(se)$data_release` names the new release.

## tcga_brca_ihc.R

Builds the patient-level receptor status table that defines TNBC in TCGA (ER,
PR and HER2 `Negative` by IHC). The paper's file was built on 2026-04-06 from
the BCR clinical XML read with TCGAbiolinks, and this script rebuilds it from
those files: the `<brca:patient>` children `bcr_patient_barcode`,
`breast_carcinoma_estrogen_receptor_status`,
`breast_carcinoma_progesterone_receptor_status` and
`lab_proc_her2_neu_immunohistochemistry_receptor_status`, renamed to the
`preferred_name` the XML declares, missing values kept as `""`, status
columns as factors with alphabetical levels, rows sorted by `patient_id`.

```bash
Rscript scripts/data_prep/tcga_brca_ihc.R \
  --out <scratch>/ihc --cache <scratch>/ihc_cache
```

Options: `--force`, `--allow-data-dir`.

**Windows.** The TCGAbiolinks layout adds about 130 characters to the cache
path, so the script uses the 8.3 short name of the cache and parses each XML
from its bytes in memory (xml2 fails on paths over 260 characters).
`GDCdownload` turns some failures into warnings, so the presence and the GDC
md5 of all 1,097 XML files are checked before parsing.

**Resources.** About 81 MB of disk for the 1,097 XML files. 5 to 14 min in
the verified runs, most of it in the GDC query and download.

**Expected hash.** 4,508 bytes, md5 `f29353dde34f97663d089d1e427218df`, sha256
`0d1cfb85a7b496fa84dfee47dc2d33a8ce047be381403b7b8f482a6eee160cb6`, a
data.frame of 1,097 patients x 4 columns with 116 TNBC by IHC.

**Equivalence with the paper's file.** Byte-identical: same md5 and sha256,
and `identical()` is TRUE, in three runs on GDC Data Release 46.0. The TNBC
selection of `pipeline.R` gives the same 116 patients.

## download_metabric.R

Downloads the METABRIC inputs of the paper from the public cBioPortal API
(study `brca_metabric`). It writes:

- `metabric_clinical.rds` and `metabric_sample_clinical.rds`, the patient and
  sample clinical tables, pivoted wide (one column per clinical attribute)
- `metabric_expression_full.rds`, the `brca_metabric_mrna` profile (Illumina
  HT-12 v3, log2 intensity) with every gene of the array that cBioPortal maps
  to an Entrez id, as a data.frame of 19,850 genes x 1,980 samples, HUGO
  symbols as row names in C-locale order, samples in the order of the study
- `metabric_gene_map_full.rds`, the Entrez id and symbol of those 19,850
  genes, written for reference. The analysis does not read it.

```bash
Rscript scripts/data_prep/download_metabric.R \
  --out <scratch>/metabric
```

Options: `--force`, `--allow-data-dir` (`--out=<dir>` also works).

Symbols are stored as cBioPortal serves them. cBioPortal writes the `orf` of
open reading frame symbols in upper case (for example `C19ORF33`), and
`read_metabric_expression()` in `_config.R` restores the HGNC case of the 190
rows that match `^C[0-9XY]+ORF[0-9]+$` when the paper reads the file. Five
symbols with a suffix stay in upper case (`C10ORF88B`, `C19ORF48P`,
`C21ORF91-OT1`, `C22ORF46P`, `CXORF51B`). None is in a signature or among the
CollecTRI targets. The fixed 7-gene subset (`MET7_GENES` in `_config.R`)
is a set of rows of this file.

**Resources.** About 45 min (180 requests of 250 symbols for 2,509 samples)
and 121 MB of disk.

**Expected hashes** (cBioPortal v7.2.0, study imported 2026-01-05, retrieved
2026-10-25):

| File | Bytes | md5 | sha256 |
|---|---|---|---|
| `metabric_clinical.rds` | 54,809 | `aa32e11b89b1093cb654755b6681e0c0` | `5572d56677e8d59bad60fc0055cd0e06a221aeb22cd0ef09a1c016070eee4bb7` |
| `metabric_sample_clinical.rds` | 31,630 | `4387d00ca644c685da1ce0ef3467e90c` | `e6d4686493c3efadf9aa1f411f2a0a065be2753f42783ae7e6febdaf2fc1935d` |
| `metabric_expression_full.rds` | 120,605,654 | `a6181c80af93b021d3ac943f1b2ba437` | `4acb9a0027af72fb2a85c1cd1e8eee1e2d82f21367f647c6fe4ff8078480ee8c` |
| `metabric_gene_map_full.rds` | 117,217 | `4ffce4b9ada3b368175805bfeb4183dd` | `e2581435a41e3bba73d4ce624b3de3038e480a10bcdc965b02ea024c5756e331` |

The `metabric_expression_full.rds` that the paper reads from `data/METABRIC`
comes from that run.

**Equivalence with the paper's files.** Both clinical tables are
byte-identical to the files the paper reads (same md5). The profile has
18 of the 19 TNBC-19 genes, with no NA. HNRNPH2 is in the cBioPortal gene
table but has no values in the profile. The profile has 16 NA cells in 11
genes, and no symbol had to be averaged.

## download_collectri.R

Re-creates the frozen CollecTRI network
`prior_knowledge/collectri_human_2026-08-05.rds`
(sha256 `5d2946a32e23cf679bd99c886dfbca63e1e369cff4650ae053320487f089fe38`).
The paper reads the snapshot through `load_collectri_snapshot()` in
`_config.R`, which checks that hash and never downloads. The rule, the
command line and the comparison with the snapshot are described in the header
of the script.

## Inputs without a download script

These files are downloaded by hand and placed under `data/` with the paths
below. The md5 values are those of the copies the paper used.

| Cohort | Path under `data/` | Source | Bytes | md5 |
|---|---|---|---|---|
| SCAN-B | `scanB/scanb2022/adjusted/SCANB.9206.genematrix_noNeg.Rdata` | Mendeley Data 10.17632/yzxtxn4nmd.3 | 1,201,139,110 | `6d9f027e7411784ead2b928442d7d068` |
| SCAN-B | `scanB/scanb2022/Supplementary Data Table 1 - 2021-12-17.xlsx` | Mendeley Data 10.17632/yzxtxn4nmd.3 | 5,260,674 | `4d6107fef4f0e8a4c58eb7476c9c5c83` |
| FUSCC-TNBC | `FUSCC-TNBC/FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv` | figshare 10.6084/m9.figshare.19783498.v5 | 119,229,733 | `44e173a7b74fe71738d245a9ffe09da0` |
| FUSCC-TNBC | `FUSCC-TNBC/mmc2.xlsx` | Jiang et al. 2019, Cancer Cell, Table S1 | 148,182 | `5b3ac3d253da1d5179a9a7a307e33a56` |
| Wang 2024 | `Wang2024/bulk_count.RDS` | Zenodo 10.5281/zenodo.14204217 | 8,408,855 | `b2122b5e88e48609e95bce2df12c32f1` |
| Wang 2024 | `Wang2024/PB_count.RDS` | Zenodo 10.5281/zenodo.14204217 | 6,617,464 | `4678950f20300f4de0e6edc781eb0c01` |
| Wang 2024 | `Wang2024/Clinical/Clinical.RDS` | Zenodo 10.5281/zenodo.14204217 | 10,886 | `fbc7c488009dcd2fe6fd74de62247e58` |
| Wang 2024 | `Wang2024/MOESM9.xlsx` | Wang et al. 2024, Supplementary Data 17 | 798,961 | `a207cd1ba94253f9eec9b51c70820dd4` |
| Wang 2024 | `Wang2024/MOESM15.xlsx` | Wang et al. 2024, Source Data | 36,905,824 | `f37b699b13481560c3d1d526a53718cd` |

**SCAN-B.** Open https://doi.org/10.17632/yzxtxn4nmd.3 (version 3 of the
dataset). Download the adjusted gene matrix `SCANB.9206.genematrix_noNeg.Rdata`
into `scanB/scanb2022/adjusted/` and the clinical table
`Supplementary Data Table 1 - 2021-12-17.xlsx` into `scanB/scanb2022/`. The
paper uses the 2021-12-17 table, not the 2023-01-13 one.

**FUSCC-TNBC.** Open https://doi.org/10.6084/m9.figshare.19783498.v5,
download the archive (about 1.2 GB) and extract
`FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv` into `FUSCC-TNBC/`. The clinical
data are Table S1 of Jiang et al., Cancer Cell 2019
(https://doi.org/10.1016/j.ccell.2019.02.001). Save it as
`FUSCC-TNBC/mmc2.xlsx`.

**Wang 2024.** Open https://doi.org/10.5281/zenodo.14204217 and download
`bulk_count.RDS` and `PB_count.RDS` into `Wang2024/` and `Clinical.RDS` into
`Wang2024/Clinical/`. From the article (Wang et al., Nat Commun 2024, 15:10232,
https://doi.org/10.1038/s41467-024-54145-w), save Supplementary Data 17 (the
file ending in `MOESM9_ESM.xlsx`) as `Wang2024/MOESM9.xlsx` and the Source
Data (ending in `MOESM15_ESM.xlsx`) as `Wang2024/MOESM15.xlsx`. The Zenodo
record declares no licence: do not redistribute these files, and never write
per-patient values derived from them to tracked outputs.

Office files can be rewritten when they are opened or synchronised, so a
fresh download of the Excel files may have another md5 with the same
content. Check the other files from the root of `data/`:

```bash
cd data
md5sum -c <<'EOF'
6d9f027e7411784ead2b928442d7d068  scanB/scanb2022/adjusted/SCANB.9206.genematrix_noNeg.Rdata
44e173a7b74fe71738d245a9ffe09da0  FUSCC-TNBC/FUSCCTNBC_Expression_RNAseqFPKM_hg38.tsv
b2122b5e88e48609e95bce2df12c32f1  Wang2024/bulk_count.RDS
4678950f20300f4de0e6edc781eb0c01  Wang2024/PB_count.RDS
fbc7c488009dcd2fe6fd74de62247e58  Wang2024/Clinical/Clinical.RDS
859fc983852e3ff24a0275e8eaf6208f  TCGA/tcga_brca_se.rds
f29353dde34f97663d089d1e427218df  TCGA/tcga_brca_ihc.rds
aa32e11b89b1093cb654755b6681e0c0  METABRIC/metabric_clinical.rds
4387d00ca644c685da1ce0ef3467e90c  METABRIC/metabric_sample_clinical.rds
a6181c80af93b021d3ac943f1b2ba437  METABRIC/metabric_expression_full.rds
EOF
```

A `tcga_brca_se.rds` rebuilt with `download_tcga_brca.R` on a later GDC Data
Release has another md5 (see its expected hashes above) and is checked with
the `identical()` comparison described in that section.
