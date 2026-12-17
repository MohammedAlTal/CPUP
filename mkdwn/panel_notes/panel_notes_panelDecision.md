# Panel decision for the Norman analysis

Mohammed signed off on `k562-review-v1` on December 2, 2026 and authorized the single-activation measurements. This record fixes the named markers, their roles and the existing scoring rule to the reviewed JSON. The JSON retains its original review-stage label so previous runs can still verify its exact bytes. Its SHA-256 digest is `708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c`. [Signed-off definition](../../input/panel_k562s/panel_k562s_panels.json) · [Biological review](panel_notes_biologicalReview.md)

| Role | Included readouts | Use |
|---|---|---|
| Primary | G1/S replication, MHC-I assembly and peptide loading, glycolytic and lactate enzymes, erythroid output | Four fixed, equally weighted sets of 4, 4, 9 and 4 markers respectively. Each set contributes one endpoint to the future primary comparison. |
| Exploratory | Cytokine components and feedback | One separate six-gene RNA score and its constituent gene shifts. |
| Descriptive | Complement-associated and cell-surface transcripts, hematopoietic regulators | Individual gene shifts for five and six markers respectively. |
| Planned sensitivity analysis | Broader historical P2 and P6 sets | Reserved for development-pair sensitivity comparisons. |

The single-target measurements use 0.05 CPM as the log pseudocount, whole-transcriptome library sizes and the lane-matched S references. The repeatability and omission diagnostics keep these panel assignments fixed. [Score calculation](panel_notes_responseScoring.md) · [Single-activation results and figures](panel_notes_singleResponseResults.md) · [Draft map](../README.md)
