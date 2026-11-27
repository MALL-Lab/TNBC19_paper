# TNBC-19 frozen signature: provenance

The published signature is a fixed panel. Every cohort is scored with the
genes and coefficients stored in two files next to this note.

| File | Content |
|---|---|
| `frozen_lasso19.tsv` | 19 genes (`ENSEMBL`, `gene_versioned`, `SYMBOL`, `beta`). The betas are LASSO-Cox coefficients in z-units of SCAN-B train (per-gene mean and SD of the 572 training patients). |
| `frozen_lasso19_age.tsv` | Age coefficient of the same fit (`0.0449243188684403`), unpenalised, on the original scale of the SCAN-B age bands. It is not part of the gene-only risk score. |

## Checksums

SHA-256 of the committed blobs (LF line endings):

| File | SHA-256 |
|---|---|
| `frozen_lasso19.tsv` | `e50d1fec7648763b942815cc164ea68126409ed2a87ecb6d4cad88e94becad7d` |
| `frozen_lasso19_age.tsv` | `9e52fde37a1afd99b3c55492b3f007403e0d7119f59c6b5ca69517763bcb4c40` |

`.gitattributes` keeps both files with LF line endings in every checkout, so
the working copy and the committed blob give the same hash. Check them with
`sha256sum` on the files or on the committed blob:

```bash
git show HEAD:frozen_lasso19.tsv | sha256sum
git show HEAD:frozen_lasso19_age.tsv | sha256sum
```

## Procedure that produced the panel

The panel was derived with the procedure below and frozen on 2026-08-05, when
its genes and coefficients were written to the two TSV files. The procedure,
on the SCAN-B training split (572 patients, 164 deaths, seed 55):

1. Univariate Cox regression of overall survival on each protein-coding gene
   (log2(FPKM + 1)), Wald p-value. Genes with raw p < 0.05 are kept: 2,344 of
   15,472.
2. z-score of the kept genes with the training mean and SD.
3. `glmnet::cv.glmnet` with `family = "cox"`, `alpha = 1`,
   `type.measure = "deviance"` and `standardize = FALSE`. The 10 inner folds
   come from an explicit `foldid = sample(rep(1:10, length.out = n))` drawn
   after `set.seed(55)`, and `set.seed(55)` is called again before
   `cv.glmnet`. Age enters unpenalised (`penalty.factor = 0`) on its original
   scale.
4. The lambda is `lambda.1se` when it keeps at least 5 genes, otherwise the
   lambda on the fitted path (100 values) whose number of non-zero gene
   coefficients is closest to the target of 20 (`TARGET_NGENES = 20`), the
   first path value, that is the largest lambda, on ties. On this fit
   `lambda.1se` = 0.0981228 keeps no gene, so the closest-count rule applies.
   The counts along the path jump from 12 to 19 to 24 genes, so the closest
   count is 19, at lambda = 0.0645583 (path value 10 of 100). The 19 genes
   give the signature its name.

For reference, `lambda.min` = 0.0424750 keeps 66 genes.

The screen shapes the gene set. With BH FDR < 0.10 instead of raw p < 0.05
(809 genes, a screening variant of `scripts/sensitivity_screening.R`), six of
the 19 frozen genes (FARP2, RBM3, CNTN3, RAD9B, BICD1, SCUBE2) are not
screened and the same lambda rule selects 21 genes, 12 of them in the frozen
panel.

## Single implementation and reproduction

`scripts/derivation.R` holds this procedure as `derive_tnbc19()`. Every script
that re-derives the panel calls it: `pipeline.R` (record derivation),
`nested_cv.R`, `nested_cv_lambda.R`, `sensitivity_lambda.R` and
`sensitivity_screening.R`. Its default arguments are steps 1 to 3 above. For
step 4 it defaults to the closest-count rule
(`lambda_rule = "nearest_target"`), which on this fit selects the same lambda
as the full rule of step 4 (`lambda_rule = "1se_else_nearest"`).

Run on the SCAN-B training matrix (15,472 genes), `derive_tnbc19()` reproduces
the panel to machine precision:

- same 19 genes in the same order
- maximum absolute difference of the gene betas 4.2e-17, of the Age
  coefficient 3.5e-17
- written with `write.table`, the same text as `frozen_lasso19.tsv`

Environment of this check: R 4.5.2, glmnet 4.1-10, survival 3.8-3,
Matrix 1.7-4.

`pipeline.R` stops the build when the derivation of the run does not reproduce
`frozen_lasso19.tsv`: different genes or order, or any gene or Age coefficient
differing by more than 1e-10. With `FREEZE_SIGNATURE <- TRUE`
(`scripts/_config.R`) it then applies the genes and coefficients read from the
TSV files. `nested_cv.R` repeats the same check on the full training set
before its outer loop.
