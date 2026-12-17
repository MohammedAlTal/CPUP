# Joung external combination cohort

The external cohort is the seven-day, H1 human embryonic stem-cell **combinatorial** overexpression experiment in GEO GSE217066. The source paper reports ten single-factor conditions, 44 double-factor conditions and three triple-factor conditions. These are published design counts. Independent scoring requires eligible lower orders and a matched reference for the planned effect scale.

## Deposited design

Joung and colleagues studied ten transcription factors using an arrayed combination design in STEMdiff APEL 2 medium. Cells from the conditions were pooled on day four and profiled on day seven. The GEO sample records enumerate three ORF assignment libraries and nine RNA libraries. Mapping library S1 covers RNA libraries S1 and S2. Mapping S2 covers RNA S3, S4 and S6. Mapping S3 covers RNA S5, S7, S8 and S9. These technical libraries identify which samples were sequenced. Independent culture replication requires a culture identifier.

The supplemental archive includes three barcode-assignment CSVs and nine expression-count CSVs. The assignment CSVs store barcodes and amplicon read support, rather than the final condition and analyzed-cell membership. The full processed AnnData file supplies the published assignment column. GEO also hosts a condition-subsampled version, which changes cell-support counts.

[Author study and Figure 7](https://doi.org/10.1016/j.cell.2022.11.026) · [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217066) · [GEO file inventory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE217nnn/GSE217066/suppl/filelist.txt) · [Sample manifest](../../stats/joung_audit/joung_audit_geoSamples.csv)

## What the annotations establish

**The released file contains 167,947 analyzed cells, ten TF-plus-GFP singles, 44 TF doubles and three TF triples. There are no cells labeled GFP-only, no-target or untreated.** The 55,925 cells labeled with GFP each received one of the ten experimental transcription factors. Treating those cells as controls would subtract real perturbations. The field `batch` has nine values. The file provides no separate biological-replicate or per-cell medium identifier.

| Annotated condition | Distinct labels | Assigned cells | Range per label | Labels with ≥30 cells |
|---|---:|---:|---:|---:|
| No-target reference | 0 | 0 | — | 0 |
| One transcription factor plus GFP | 10 | 55,925 | 93–24,499 | 10 |
| Two transcription factors | 44 | 109,553 | 5–29,194 | 37 |
| Three transcription factors | 3 | 2,469 | 12–1,394 | 2 |

The 30-cell threshold is a project review rule applied to pooled condition counts. All 44 measured doubles have both corresponding single-factor labels. Seven doubles fall below 30 cells. KLF4 + PAX5 is the one missing combination among 45 possible pairs. Forty-nine of the 57 conditions appear in all nine batch codes. Use the batch-level table to determine the support for each future contrast. **Zero doubles or triples currently meet all requirements for a matched-control WATSON effect.** The 37 and two counts refer solely to arms with enough cells.

![Annotated cell counts for the ten factors and their pairs](../../stats/joung_audit/joung_audit_conditionSupport.png)

[Condition labels and counts](../../stats/joung_audit/joung_audit_conditionCounts.csv) · [Batch counts](../../stats/joung_audit/joung_audit_conditionStrata.csv) · [Missing lower orders and reference counts](../../stats/joung_audit/joung_audit_lowerOrderSupport.csv) · [Vector figure](../../stats/joung_audit/joung_audit_conditionSupport.svg)

### Which triples have their lower-order measurements?

| Triple | Triple cells | Three constituent double cell counts | What is supported at 30 cells |
|---|---:|---|---|
| MSGN1 + PTF1A + FLI1 | 1,394 | 15,878 / 946 / 1,870 | All three singles, all three doubles and the triple |
| FERD3L + NHLH1 + CDX1 | 1,063 | 6,402 / 5,063 / 681 | All three singles, all three doubles and the triple |
| PAX5 + CDX1 + HNF4A | 12 | 68 / 7 / 106 | Both the triple and PAX5 + HNF4A fall below threshold |

The missing baseline applies to all three contrasts. Counts describe how many assigned cells supply each measurement. They do not estimate uncertainty across biological cultures.

### Which shared programs are present on the feature axes?

Only gene identifiers were inspected. On the processed feature axis, 8,506 unique symbols cover at least four retained genes for three shared candidates and no complete passing definition. On the raw feature-name axis, 37,302 unique symbols cover at least four markers for **all 38** passing shared programs, and **37** have every retained marker. The translation initiation/elongation panel lacks EIF4A1 on that axis. Keep its omission explicit if a future external version is defined. The remaining candidate failed its original shared-panel technical screen. Axis presence establishes identifier coverage. Expression detectability and data units would need a later, separately authorized check. [Exact matches on both axes](../../stats/joung_audit/joung_audit_markerAxis.csv)

## Evaluation decisions

Freeze panel definitions and transfer coefficients using development screens. Retain the ORF identifier with the symbol so distinct isoforms stay identifiable. At evaluation, define the cell line, assay, medium, control and lower-order conditions explicitly. A GFP component paired with a transcription factor supplies the single-target response. A no-target condition in the same experimental context would supply the baseline for a control-referenced additive forecast. Donor, culture or batch effects cannot be assessed from read libraries alone.

Use measured lower orders separately for the higher-order task. For a triple ABC, predict its value under main effects and pairwise interactions using AB, AC and BC, subtract A, B and C, then add the baseline. Compare that prediction with the observed triple after the models and eligible conditions are fixed. Three triple identities give individual case studies. For the double task, the authors' simple mean of the two single expression profiles is an important comparator once output scales and references are aligned.

If a same-context baseline is unavailable, a separate, explicitly defined contrast can recover a comparison that does not require it. For example, averaging two single profiles forecasts an absolute profile in the units of those input profiles. Establish unit compatibility and a comparison metric before releasing outcomes. Such a test would answer a different question from transfer of a control-referenced log₂ response.

## Reproducing the annotation audit

From the repository root, use the optional cohort dependencies and an external cache. The full archive is 5,825,390,871 compressed bytes. Allow roughly 35 GiB of scratch space for the archive and its 29 GiB expanded copy. The aggregation uses CPU. The command pins the hashes of the GEO sample metadata and the full processed file.

```sh
python3 -m pip install -e '.[cohorts]'
python3 -m cdse_panel.joung.metadata_cli --cache "$HOME/.cache/cdse/joung-metadata"
```

The four dataset selections were `/obs/TF`, `/obs/batch`, `/var/_index` and `/raw/var/_index`. Legacy AnnData categorical codebooks were read only to decode the two observation annotations. The public outputs are aggregate design counts and marker-name matches. No expression arrays, cell embeddings, clusters, pair measurements, model fits or prediction errors enter these outputs. A regression fixture contains dangling links where the expression matrix and cluster values would be. The audit succeeds using the separate design annotations in that fixture.

[Code](../../codes/joung_audit/joung_audit_metadataCli.py) · [Reader and field allowlist](../../codes/joung_audit/joung_audit_metadataOnly.py) · [Metadata-only tests](../../tests/model_tests/model_tests_joungMetadata.py) · [Source receipts and paths read](../../stats/joung_audit/joung_audit_manifest.json)
