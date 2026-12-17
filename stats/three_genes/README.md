# Adamson triple perturbations

Exploratory test of third-order responses in the Adamson screen.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/three_genes/README.md)

## Tables

| File | Description |
| --- | --- |
| [three_genes_armScores.csv](three_genes_armScores.csv) | Arm scores. Fields include `program`, `treatment`, `arm`, `n_markers`. |
| [three_genes_armSupport.csv](three_genes_armSupport.csv) | Arm support. Fields include `treatment`, `arm`, `guide identity`, `half`. |
| [three_genes_markerCoverage.csv](three_genes_markerCoverage.csv) | Marker coverage. Fields include `program_id`, `stable_gene_id`, `norman_symbol`, `wessels_symbol`. |
| [three_genes_thirdOrder.csv](three_genes_thirdOrder.csv) | Third order. Fields include `program`, `treatment`, `markers`, `n_registered`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [three_genes_armCounts.npz](three_genes_armCounts.npz) | Arm counts. Arrays include `gene_ids`, `counts`, `library`, `treatments`. |

## Figures

| Figure | Formats |
| --- | --- |
| Upr third order | [PNG](three_genes_figuresUprThirdOrder.png) |

## Settings, records and references

| File | Description |
| --- | --- |
| [three_genes_source.json](three_genes_source.json) | Source. |
