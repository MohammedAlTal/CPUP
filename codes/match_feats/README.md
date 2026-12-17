# Matched random panel features

Build size-matched comparison panels for the five biological families.

[Analysis code](../README.md) · [Repository guide](../../README.md)

## Python modules

| File | Description |
| --- | --- |
| [match_feats_eligibleGenes.py](match_feats_eligibleGenes.py) | Retain eligible, non-target genes absent from all 32 registered outcome panels. |
| [match_feats_iterRandomFamilies.py](match_feats_iterRandomFamilies.py) | Yield measured biological and randomized single inputs; write replay hashes and match diagnostics. |
| [match_feats_markerPermutation.py](match_feats_markerPermutation.py) | Map every eligible gene to a unique donor in its frozen stratum. |
| [match_feats_matchingStrata.py](match_feats_matchingStrata.py) | Split sorted genes at seven alternating detection/abundance medians, breaking ties by stable ID. |
| [match_feats_measureParentPool.py](match_feats_measureParentPool.py) | Archive sufficient integer counts for the registered single and control cell views. |
| [match_feats_package.py](match_feats_package.py) | Control-matched random family predictors measured from single perturbations. |
| [match_feats_parentShifts.py](match_feats_parentShifts.py) | Convert full and complementary integer pools to the frozen lane-matched log2 RNA shifts. |
| [match_feats_singleTotals.py](match_feats_singleTotals.py) | Pool selected marker UMIs and endogenous lane libraries within each single or control group. |
