# Third-party notice: collectri_human_2026-08-05.rds

`collectri_human_2026-08-05.rds` in this folder is third-party content. It is
not covered by the MIT licence of the code, nor by the CC BY 4.0 licence of
the results, figures, frozen signature files and documentation of this
repository. It keeps the licences of the resources it was built from, listed
below. Keep this notice with any copy of the file.

## What the file is

An adaptation of the CollecTRI transcription factor to target network:

- Müller-Dott S, Tsirvouli E, Vazquez M, Ramirez Flores RO, Badia-i-Mompel P,
  Fallegger R, Türei D, Lægreid A, Saez-Rodriguez J. Expanding the coverage
  of regulons from high-confidence prior knowledge for accurate estimation of
  transcription factor activities. Nucleic Acids Research. 2023,
  51(20):10934-10949. https://doi.org/10.1093/nar/gkad841

It was obtained on 2026-08-05 from the OmniPath web service
(`https://omnipathdb.org/interactions?datasets=collectri&genesymbols=true&fields=sources,references`):

- Türei D, et al. Integrated intra- and intercellular signaling knowledge for
  multicellular omics analysis. Molecular Systems Biology. 2021,
  17:e9923. https://doi.org/10.15252/msb.20209923

## Changes made

The OmniPath table (64,516 rows) was reduced to `data.frame(source, target,
mor)` with 61,036 signed interactions:

1. The sign of each row was taken from `consensus_stimulation` and
   `consensus_inhibition`, then from `is_stimulation` and `is_inhibition`.
2. Self-loops and rows without gene symbols were removed.
3. Rows were aggregated by `(source, target)` with the majority sign. Pairs
   without a signed row, or with a tie, were dropped.

`../scripts/data_prep/download_collectri.R` applies the same rule. `README.md`
in this folder documents the provenance and the SHA-256 of the file.

## Licences of the sources

CollecTRI integrates several curated resources, and each keeps its own
licence. As listed by OmniPath for these resources:

| Resource | Licence |
|---|---|
| TRRUST | CC BY-SA 4.0, https://creativecommons.org/licenses/by-sa/4.0/ |
| HTRIdb | GNU LGPL v3, https://www.gnu.org/licenses/lgpl-3.0.html |
| GEREDB | Academic Free License 3.0, https://opensource.org/licenses/AFL-3.0 |
| ExTRI, TFactS, CytReg, SIGNOR, IntAct, GO annotations (GOA) | CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ |
| Other CollecTRI sources | as listed by OmniPath for each resource, https://omnipathdb.org/ |

The file does not record which resource supports each interaction, so the
whole file is distributed under these combined terms. To the extent that it
contains material from TRRUST, the adaptation is shared under CC BY-SA 4.0.

When you use this file, cite CollecTRI and OmniPath (above) and, where
relevant, the original resources.
