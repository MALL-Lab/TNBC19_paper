# Licences of this repository

| Content | Licence |
|---|---|
| Code: `build_paper.sh`, the R scripts in `scripts/` and `scripts/data_prep/`, and `cluster/run_pipeline.sbatch` | MIT, see `../LICENSE` |
| Results and figures: `results/` and `figures/` | CC BY 4.0 (below) |
| Frozen signature: `frozen_lasso19.tsv`, `frozen_lasso19_age.tsv` and `FROZEN_SIGNATURE.md` | CC BY 4.0 (below) |
| Documentation: the Markdown files (including `scripts/data_prep/README.md` and `prior_knowledge/*.md`), `DATA_INPUTS.tsv` and `scripts/data_prep/tcga_brca_se_column_order.txt` | CC BY 4.0 (below) |
| `prior_knowledge/collectri_human_2026-08-05.rds` | third-party, composite licence of its sources, see `../prior_knowledge/NOTICE.md` |

## Creative Commons Attribution 4.0 International (CC BY 4.0)

The results, figures, frozen signature files and documentation listed above
are licensed under the Creative Commons Attribution 4.0 International licence.
The legal code is at https://creativecommons.org/licenses/by/4.0/legalcode
and a summary at https://creativecommons.org/licenses/by/4.0/.

Attribution: cite the manuscript and this repository as given in
`../CITATION.cff`.

Third-party values inside these files keep the terms of their sources, as
stated in `../README.md` (section "What is redistributed and what is not"). In
particular, the per-patient SCAN-B values of
`results/nested_cv_oof_predictions.tsv` and `results/tnbc_subtypes_signed.tsv`
come from a CC BY 4.0 data release that must be attributed as given there.
The input data themselves are not part of this repository.
