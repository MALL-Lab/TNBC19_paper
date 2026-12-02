# TNBC-19: analysis code

[![Code licence: MIT](https://img.shields.io/badge/Code_licence-MIT-yellow.svg)](LICENSE)
[![Results licence: CC BY 4.0](https://img.shields.io/badge/Results_licence-CC_BY_4.0-lightgrey.svg)](LICENSES/README.md)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24585448.svg)](https://doi.org/10.5281/zenodo.24585448)
[![Preprint](https://img.shields.io/badge/Preprint-medRxiv-lightgrey.svg)](https://doi.org/10.64898/2026.11.30.26369311)
![Funding](https://img.shields.io/badge/Funding-PID2024--162441OA--I00-C6007D)
[![MALL Lab](https://img.shields.io/badge/MALL-Lab-233452)](https://mall-lab.github.io/)

Code, reference outputs and figures of the manuscript

> Fernandez-Lozano C, Martínez-Rodríguez L, V.-del-Río P. A 19-gene
> transcriptomic signature associated with immune infiltration and overall
> survival in triple-negative breast cancer. Preprint, medRxiv, 2026.
> DOI: [10.64898/2026.11.30.26369311](https://doi.org/10.64898/2026.11.30.26369311).

The repository rebuilds every table and figure of the manuscript and its
supplement from the public input data: the derivation of the frozen 19-gene
signature (TNBC-19) on SCAN-B, its validation in TCGA-BRCA, METABRIC,
FUSCC-TNBC and the spatial TNBC series of Wang et al. 2024, the benchmark
against published signatures, the clinical, calibration and sensitivity
analyses, the transcription factor and immune analyses, and the figures.
No input data are included (see [Data](#data)).

To cite the code, use `CITATION.cff` (the Zenodo DOI of each release is added
there). Contact: Carlos Fernandez-Lozano, carlos.fernandez@udc.es.

## Layout

```
README.md, LICENSE, LICENSES/, CITATION.cff, .zenodo.json
DATA_INPUTS.tsv          every input file read under data/, with its source,
                         licence, size and hashes
.here                    root marker for here::here()
build_paper.sh           runs every step in order
scripts/                 R scripts. _config.R, derivation.R and signatures.R
                         are sourced by the others, not run
scripts/data_prep/       scripts and instructions that obtain the inputs
frozen_lasso19.tsv       the frozen panel: 19 genes and their coefficients
frozen_lasso19_age.tsv   Age coefficient of the same fit
FROZEN_SIGNATURE.md      how the frozen panel was produced and checked
prior_knowledge/         frozen CollecTRI network (third-party, see NOTICE.md)
results/                 reference outputs of the run behind the manuscript
                         and session_info.txt (versions and input hashes)
figures/                 main and supplementary figures
cluster/                 SLURM example for the CESGA FinisTerrae III cluster
data/                    the input files (not included, see Data)
```

The scripts build every path from the root of the repository, which
`here::here()` finds from the `.here` file. Run them with the working
directory at the root or below it. The input data are read from `data/`, or
from the folder named by the environment variable `TNBC19_DATA_DIR` when it
is set.

The benchmark tables of `results/` name the published signatures by internal
keys. Some keys do not give the first author of the publication: `Yang_3` and
`Yang_3gene_ICG` are Liu 2022, `Keenan_2` and `Keenan_2gene` are Alsaleem
2020, and `Xu2023_stemness` is Gul 2023. `SIGNATURE_LABELS` in
`scripts/signatures.R` maps the keys of `benchmark_fair.tsv` and
`benchmark_primary.tsv` to their published labels, and
`benchmark_all_signatures.tsv` (written by `pipeline.R`) uses the longer
keys. In these tables the column `Fair` is `TRUE` for an independent
comparison, one in which the signature was not trained on the patients of
the evaluation cohort.

## Requirements

The reference run used R 4.5.2 on Windows 11 with Bioconductor 3.22 packages.
Key package versions, as recorded in `results/session_info.txt`:

| Package | Version | Package | Version |
|---|---|---|---|
| glmnet | 4.1.10 | decoupleR | 2.16.0 |
| survival | 3.8.3 | GSVA | 2.4.9 |
| survminer | 0.5.2 | SummarizedExperiment | 1.40.0 |
| rms | 8.1.1 | clusterProfiler | 4.18.4 |
| boot | 1.3.32 | ReactomePA | 1.54.0 |
| survIDINRI | 1.1.2 | org.Hs.eg.db | 3.22.0 |
| pec | 2025.6.24 | GO.db | 3.22.0 |
| timeROC | 0.4.1 | reactome.db | 1.95.0 |
| riskRegression | 2026.3.11 | AnnotationDbi | 1.72.0 |
| dcurves | 0.5.1 | dplyr | 1.2.0 |
| digest | 0.6.39 | tidyr | 1.3.2 |
| openssl | 2.3.5 | tibble | 3.3.1 |
| readxl | 1.4.5 | ggplot2 | 4.0.2 |
| here | 1.0.2 | patchwork | 1.3.2 |
| magick | 2.9.1 | ggrepel | 0.9.7 |
| DiagrammeR | 1.0.11 | cowplot | 1.2.0 |
| DiagrammeRsvg | 0.1 | svglite | 2.2.2 |
| rsvg | 2.7.0 | | |

The `sessionInfo()` of the step that writes the file is at the end of
`session_info.txt`, and the versions of the packages loaded by the other
steps are listed above it. The scripts of `scripts/data_prep/` also need
TCGAbiolinks (2.38.0 in the verified runs), TCGAbiolinksGUI.data, xml2, httr
and jsonlite (listed in the header of each script).

## Data

Place the inputs under `data/` at the root of the repository, with the paths
listed in `DATA_INPUTS.tsv`. `data/` can be a folder or a link to one, or
the inputs can stay elsewhere with `TNBC19_DATA_DIR` set to their folder.
`scripts/data_prep/README.md` gives the download steps and the expected hashes.

| Cohort | Source | Licence | How to obtain |
|---|---|---|---|
| SCAN-B | Mendeley Data, https://doi.org/10.17632/yzxtxn4nmd.3 | CC BY 4.0 | manual download |
| TCGA-BRCA | NCI Genomic Data Commons, project TCGA-BRCA | GDC open access | `download_tcga_brca.R`, `tcga_brca_ihc.R` |
| METABRIC | cBioPortal, study `brca_metabric` | ODbL 1.0 | `download_metabric.R` |
| FUSCC-TNBC expression | figshare, https://doi.org/10.6084/m9.figshare.19783498.v5 | CC BY 4.0 | manual download |
| FUSCC-TNBC clinical | Table S1 of Jiang et al., Cancer Cell 2019, https://doi.org/10.1016/j.ccell.2019.02.001 | Elsevier user licence, no redistribution | manual download |
| Wang 2024 | Zenodo, https://doi.org/10.5281/zenodo.14204217 | no licence declared | manual download |
| Wang 2024 supplements | Wang et al., Nat Commun 2024, https://doi.org/10.1038/s41467-024-54145-w | CC BY-NC-ND 4.0 (article) | manual download |

The scripts never download data at run time. The CollecTRI network is read
from `prior_knowledge/` and its SHA-256 is checked.

## Running

```bash
bash build_paper.sh
```

`build_paper.sh` uses `$RSCRIPT` when it is set, otherwise `Rscript` on the
`PATH` or the default Windows installation of R 4.5.2. Each step runs with
`Rscript --vanilla`, which reads no `.Rprofile` or `.Renviron` file, so the
packages must be in the default library or in one named by `R_LIBS_USER` in
the environment. The reference run took 30 to 45 minutes in a single R
process on a Windows 11 workstation. Rebuilding the TCGA input with
`download_tcga_brca.R` needs about 14 GB of RAM and 5.3 GB of disk (see
`scripts/data_prep/README.md`).

- The run overwrites `results/` and `figures/`. In a clone of this
  repository, `git status` and `git diff` show every difference from the
  reference outputs.
- The run stops when a frozen input does not match its SHA-256 in
  `scripts/_config.R`: the two `frozen_lasso19*.tsv` files (kept with LF line
  endings by `.gitattributes`), the CollecTRI snapshot and
  `data/METABRIC/metabric_expression_full.rds`. A METABRIC file rebuilt with
  `download_metabric.R` has the same bytes only when cBioPortal serves the
  same data and the file is written with R 4.5.2 (see
  `scripts/data_prep/README.md`).
- `pipeline.R` also stops when the derivation of the run does not reproduce
  the frozen panel (`FROZEN_SIGNATURE.md`).
- FUSCC-TNBC and Wang 2024 are optional. Without their inputs, steps 09 and
  09b are skipped, and the scripts that read their data or their per-patient
  caches leave these cohorts out. `headline_summary.R` instead reads the
  reference tables of `results/` when they exist (`validation_fuscc.tsv`,
  `fuscc_hr_per_sd.tsv`, `fuscc_calibration_slope.tsv`,
  `wang_validation.tsv`), so delete those files first if the rows of these
  cohorts should be absent from `headline_summary.tsv`. The reference run
  had both cohorts, and a run without them has not been tested end to end.
- `cluster/run_pipeline.sbatch` is an example SLURM job for CESGA
  FinisTerrae III. Its R module provides Bioconductor 3.21, not the 3.22 of
  the reference run, so the outputs can differ. Adapt the partition, the
  module and the library path to another cluster.

## What is redistributed and what is not

- **Input data: not redistributed.** `DATA_INPUTS.tsv` lists every input file
  with its source, licence, size, md5 and SHA-256.
- **Wang 2024: no per-patient values.** The Zenodo record declares no
  licence, so neither the data nor any per-patient value derived from them is
  included. `results/` holds only aggregated statistics of this series
  (`wang_validation.tsv`, `wang_biology.tsv`, `wang_archetypes.tsv` and the
  Wang rows of the cross-cohort tables). The per-patient cache that
  `wang_validation.R` writes (`results/wang_risk_scores.rds`) is ignored by
  git. The only patient-level detail of this series in the repository is the
  identifiers of the two samples without overall survival, which
  `wang_validation.R` excludes (`EXCLUDED_IDS`).
- **FUSCC-TNBC clinical table: not redistributed.** `fuscc_validation.R`
  writes `results/fuscc_risk_scores.tsv` with the RFS time, RFS status and
  age of each patient copied from Table S1 of Jiang et al. 2019. That table
  is under the Elsevier user licence, which does not allow redistribution, so
  the file is not included and is ignored by git. The aggregated FUSCC-TNBC
  results are included.
- **Intermediate `.rds` files: not included.** They are large, some hold
  per-patient values, and the pipeline regenerates them.
- **Per-patient SCAN-B tables: included.**
  `results/nested_cv_oof_predictions.tsv` (sample, fold, overall survival and
  out-of-fold risk scores) and `results/tnbc_subtypes_signed.tsv` (sample,
  risk score and Lehmann and Burstein subtype calls) contain per-patient
  values from Vallon-Christersson J, RNA Sequencing-Based Single Sample
  Predictors of Molecular Subtype and Risk of Recurrence for Clinical
  Assessment of Early-Stage Breast Cancer, Mendeley Data, V3, 2023,
  https://doi.org/10.17632/yzxtxn4nmd.3, licensed under CC BY 4.0
  (https://creativecommons.org/licenses/by/4.0/), the data release of Staaf
  et al., npj Breast Cancer 2022, https://doi.org/10.1038/s41523-022-00465-3.
  Changes: the overall survival columns are copied unchanged from its
  Supplementary Data Table 1, and the risk scores and subtype calls were
  computed in this study.
- **METABRIC: aggregated results only.** Contains information from the
  METABRIC study (`brca_metabric`) of cBioPortal for Cancer Genomics, which
  is made available under the ODC Open Database License (ODbL) v1.0. No
  per-patient METABRIC value is included.
- **TCGA.** The results shown here are in part based upon data generated by
  the TCGA Research Network: https://www.cancer.gov/tcga.
  `scripts/data_prep/tcga_brca_se_column_order.txt` lists the TCGA aliquot
  barcodes of the input file in their order, and no clinical or expression
  value.
- **CollecTRI network: included as third-party content.**
  `prior_knowledge/collectri_human_2026-08-05.rds` keeps the composite
  licence of its sources (see `prior_knowledge/NOTICE.md`).
- **Gene Ontology.** `results/enrichment_go_bp.tsv` contains Gene Ontology
  term identifiers and names (Gene Ontology Consortium, CC BY 4.0).

## Licences

- Code (`build_paper.sh`, the R scripts in `scripts/` and
  `scripts/data_prep/`, and `cluster/run_pipeline.sbatch`): MIT, see
  `LICENSE`.
- Results, figures, the frozen signature files, `DATA_INPUTS.tsv`,
  `scripts/data_prep/tcga_brca_se_column_order.txt` and the documentation:
  CC BY 4.0, see `LICENSES/README.md`.
- Third-party content keeps its own licence: the CollecTRI network
  (`prior_knowledge/NOTICE.md`) and the per-patient SCAN-B values (CC BY 4.0
  of the source, attribution above).

## Funding

Project PID2024-162441OA-I00 funded by MICIU/AEI/10.13039/501100011033 and by
ERDF, EU. This work was also supported by RePo-SUDOE (project reference
S1/1.1/P0033), a project co-financed by the Interreg Sudoe Programme through
the European Regional Development Fund (ERDF). This research project was made
possible through the access granted by the Galician Supercomputing Center
(CESGA) to its supercomputing infrastructure.

## Provenance

The reference outputs in `results/` and `figures/` come from a complete run
of `build_paper.sh` on the code of this repository, started from a tree
without any cached intermediate file on 26 November 2026. The run is
recorded in `results/session_info.txt`, which `scripts/00_session_info.R`
writes in step 00: the R and package versions, the linear algebra libraries,
the sources of the annotation databases and the SHA-256 of the frozen
inputs. Its paths are relative to the repository (`<repo>`) and to the data
folder (`<data>`). It records no host name and no git information.
