# Whole-target holdout

Exclude a perturbation target from both panel construction and model training.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/genes_split/README.md)

## Python modules

| File | Description |
| --- | --- |
| [genes_split_discoverCoresponse.py](genes_split_discoverCoresponse.py) | Learn marker sets from an explicitly selected training single-target RNA matrix. |
| [genes_split_fitTargetHoldout.py](genes_split_fitTargetHoldout.py) | Train and evaluate Norman co-response ridge with whole targets excluded. |
| [genes_split_iterHoldoutPanels.py](genes_split_iterHoldoutPanels.py) | Discover panels without each named single, then measure its RNA using the frozen memberships. |
| [genes_split_matchedPanelScores.py](genes_split_matchedPanelScores.py) | Pool each frozen panel and all its matched assignments over the same single-target measurements. |
| [genes_split_package.py](genes_split_package.py) | Whole-target validation of Norman single-response panels. |
| [genes_split_predictRidgeScope.py](genes_split_predictRidgeScope.py) | Predict a held split with the registered program-wise residual ridge. |
| [genes_split_verifyRegisteredRidge.py](genes_split_verifyRegisteredRidge.py) | Reconcile the held-target solver with the earlier fixed-panel benchmark. |
