# Adamson triple perturbations

Exploratory test of third-order responses in the Adamson screen.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/three_genes/README.md)

## Python modules

| File | Description |
| --- | --- |
| [three_genes_assignArms.py](three_genes_assignArms.py) | Assign eight factorial arms within treatment and split each construct into two cell halves. |
| [three_genes_package.py](three_genes_package.py) | Measure one K562 three-gene perturbation under three exposures. |
| [three_genes_plotThirdOrder.py](three_genes_plotThirdOrder.py) | Plot the prespecified unfolded-protein-response contrasts and their disjoint cell halves. |
| [three_genes_poolCounts.py](three_genes_poolCounts.py) | Pool GEO coordinates into marker counts and whole-library totals for each arm and half. |
| [three_genes_primaryMarkers.py](three_genes_primaryMarkers.py) | Retain the 32 primary programs and their 749 unique genes from the shared freeze. |
| [three_genes_thirdOrder.py](three_genes_thirdOrder.py) | Calculate the eight-arm log-RNA contrast and masked-marker sensitivity within each treatment. |
