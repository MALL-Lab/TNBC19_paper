# Prior knowledge snapshots

Frozen copies of the prior-knowledge resources that the paper reads. The
analysis scripts load them from this folder and never download them live.

## collectri_human_2026-08-05.rds

CollecTRI human transcription factor to target network, as used for the TF
activity analyses (ULM, decoupleR) in `scripts/ulm_collectri.R` and
`scripts/ulm_collectri_validation.R`.

| Field | Value |
|---|---|
| Content | `data.frame(source, target, mor)`, `mor` integer (+1 or -1) |
| Interactions | 61,036 |
| TFs (unique `source`) | 1,196 |
| Targets (unique `target`) | 6,582 |
| Download date | 2026-08-05, 11:41 UTC, on the CESGA cluster |
| Source | OmniPath REST API, `https://omnipathdb.org/interactions?datasets=collectri&genesymbols=true&fields=sources,references` (64,516 rows) |
| File size | 150,230 bytes |
| SHA-256 | `5d2946a32e23cf679bd99c886dfbca63e1e369cff4650ae053320487f089fe38` |

### Provenance

This file is the network that both ULM steps of the paper read, and it is the
reference copy of that network. The OmniPath table downloaded on 2026-08-05
(64,516 rows) was reduced to signed interactions with this rule:

1. Row sign from `consensus_stimulation` / `consensus_inhibition` first, then
   from `is_stimulation` / `is_inhibition`, 0 when neither resolves it.
2. Self-loops and missing gene symbols removed.
3. Aggregation by `(source, target)` with the sign of the sum of the non-zero
   row signs (majority). Pairs without a signed row, or tied, are dropped.

`scripts/data_prep/download_collectri.R` re-creates the network with exactly
this rule. It needs an explicit `--out` directory and writes a provenance file.

The table above gives the provenance of the download. The versions of R and
of the packages used to compute the results are in `results/session_info.txt`.

### How it is loaded

`load_collectri_snapshot()` in `scripts/_config.R` reads this file, checks its
SHA-256 against `COLLECTRI_SHA256` and stops with an error if the file is
missing or the hash differs. It never downloads. The OmniPath server exposes
no release identifier, so a live download on another date may return a
different network. Reading this frozen copy keeps the TF activity results
tied to the network they were computed with.

### Comparing a rebuild with this snapshot

RDS serialisation is not byte-stable, so a rebuilt file does not reproduce the
SHA-256 above even when the network is the same. Compare the content with
`identical(readRDS("<out>/collectri_human.rds"), load_collectri_snapshot())`.
Without a release identifier on the server, a rebuild on a later date may
legitimately differ.

### Licence

This file is third-party content and keeps the composite licence of the
CollecTRI sources. TRRUST is CC BY-SA 4.0, HTRIdb is LGPL v3, GEREDB is AFL
3.0, ExTRI, TFactS, CytReg, SIGNOR, IntAct and GOA are CC BY 4.0, and the
other sources keep the licence listed by OmniPath. It is not covered by the
licences of the code or of the results of the repository. `NOTICE.md` in
this folder gives the attribution, the licence of each source and the changes
made.
