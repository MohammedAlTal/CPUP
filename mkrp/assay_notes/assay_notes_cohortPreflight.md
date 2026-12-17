# Screen eligibility and count integrity

The audit uses condition labels, count totals and feature names. The 30-cell threshold applies separately to the pair and each of its two parents. It measures whether a comparison is feasible. Biological interpretation and measurement reliability require separate review. [Cohort summary](../../stats/assay_audit/assay_audit_summary.csv) · [All 183 external pair decisions](../../stats/assay_audit/assay_audit_externalPairSupport.csv) · [Checksums and checks](../../stats/assay_audit/assay_audit_manifest.json)

| Screen | Single conditions | Observed pairs | Both singles present | ≥30 cells in each of the three conditions |
|---|---:|---:|---:|---:|
| Norman | 105 | 131 | 131 | 131 |
| Wessels | 28 | 158 | 158 | 136 |
| ComboSciPlex | 6 | 25 | 7 | 7 |

## Norman

The local H5AD contains 111,445 cells, 223 fewer than the GEO matrix. After guide QC, 91,168 singlets remain. The 105 single counts and complete 131-row pair inventory match the freeze. The extra 2,427 controls in the panel notes belong to `NegCtrl1_NegCtrl0`. Excluding them leaves 7,275 out of 9,702 control singlets. Recreating the three balanced pools reproduces each 2,425-barcode hash exactly. Keep the original assignments and use the S pool for new control-based marker selection. [Frozen reference](../../stats/pairs_split/pairs_split_manifest.json) · [Selection rules](assay_notes_interventionsAndControls.md)

Every registry symbol occurs on its cohort’s feature axis. Norman symbols `BLOC1S5` and `PIK3R3` each map to multiple features. Resolve their gene identifiers or document how counts are combined before scoring any affected panel. A matching symbol establishes availability only.

## Wessels

The file contains 2,188 single-target cells, 28,095 double-target cells and 424 non-targeting controls. All 30,707 barcodes, condition labels, assignment classes, array IDs, lanes, RNA totals and detected-gene counts match the original GEO annotations after harmonizing barcode suffixes and non-targeting labels. [GSE213957](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213957) · [Wessels et al.](https://www.nature.com/articles/s41592-022-01705-x)

Two different selections produce **26 singles**. The 26 targets represented in pairs omit the single-only ATXN7L3 and CD14. The 26 singles with at least 30 cells omit MYB (15 cells) and MED13L (27). Applying that cutoff to individual conditions gives 26 singles and 157 doubles, consistent with the registry’s 183 conditions. The precise registry selection needs its source code or condition list for confirmation. Enforcing support across all three measurements removes 16 MYB pairs, five MED13L pairs and DOT1L + SSRP1 (29 double cells), leaving **136 candidates involving 24 parents**.

### Before forecasting

1. **Define the RNA denominator.** The integer-valued `X` matrix contains 322,931,271 counts. Every feature total matches `var/ncounts`. Every cell total differs from `obs/ncounts`, which sums to 321,353,562. The final 421 features start with eight engineered labels followed by 413 construct-related labels. Use the 20,631 columns preceding `eGFP` as a provisional endogenous RNA axis and recompute each cell’s library size on that axis. Their total is 321,216,387. The remaining difference from the published RNA totals needs a feature-level reconciliation before claiming identical normalization.
2. **Select endpoints independently of doubles.** Two flagged co-response panels, COR1 and COR7, contain construct identifiers. Exclude technical features before normalization, feature selection and panel learning. Exclude all 28 perturbation names and their aliases from marker sets. Recheck expression, coherence and repeatability using only the designated controls and single measurements. The exported registry includes response checks across conditions, so filtering by its overall pass flag can select on double outcomes.
3. **Preserve dependence.** Controls number 51, 118, 103 and 152 across lanes. Every condition occurs in all four lanes. Balance reference assignments by lane, keep the same control draw across conditions sharing a lane, and examine sensitivity to the smallest lane. Keep all cells and array versions of a pair together when forming folds. Of 158 pairs, 141 have two observed array versions and 17 have one. Distinguish repeatability across cell halves from agreement across arrays.
4. **Freeze the comparison.** Use Wessels-specific scales and folds, fix the endpoint rule and model choices before scoring the doubles, and report shared-parent sensitivity. A successful result would support reuse of the forecasting procedure in a second context. Coefficients trained on Norman would need a separately specified transfer test.

## ComboSciPlex

Use `layers/counts`. Its per-cell sums match `obs/total_counts` for all 63,378 cells. The `n.umi` field differs in 41,415 cells. Each of the 32 conditions has three exclusive wells. Aggregate within wells and keep all wells of a condition together. The seven pairs match by drug name only. The supplied metadata lack per-condition dose and exposure columns. Use these seven for descriptive checks and resolve dose discrepancies before importing singles from another screen. [Study and dose records](assay_notes_screenEvidence.md)

The additional Stephenson file has patient and disease annotations without matched perturbation-pair labels. The audit excludes it from the three-screen comparison.

## Reproduce

From the repository root, use Python 3.11 or newer with the project dependencies and h5py. The checked run used h5py 3.16.0. Place the three H5AD files under `data/h5ad/` and the supplied registry under `data/csv/`. The following commands also reproduce the original GEO annotation check.

```sh
python -m pip install -e . 'h5py>=3.10,<4'
curl -fsSL -o /tmp/GSE213957_THP1-CaRPool-seq.metadata.tsv.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213957/suppl/GSE213957_THP1-CaRPool-seq.metadata.tsv.gz
python -m cdse_panel.cohort_audit_cli \
  --wessels-metadata /tmp/GSE213957_THP1-CaRPool-seq.metadata.tsv.gz
```

The optional `--wessels-metadata` input adds the original barcode and annotation comparison to the manifest. The audit streams sparse counts in blocks on CPU. [Study context](assay_notes_screenEvidence.md) · [Project map](../README.md)
