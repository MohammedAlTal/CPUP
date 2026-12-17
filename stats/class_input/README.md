# Inputs for the five panel families

Marker membership and measured features for the five biological definitions of a program.

[Results and figures](../README.md) · [Repository guide](../../README.md) · [Analysis code](../../codes/class_input/README.md)

## Tables

| File | Description |
| --- | --- |
| [class_input_controlGenes.csv](class_input_controlGenes.csv) | Control genes. Fields include `stable_gene_id`, `norman_symbol`, `norman_detection_fraction`, `norman_control_cpm`. |
| [class_input_normanMemberships.csv](class_input_normanMemberships.csv) | Norman memberships. Fields include `role`, `family`, `program`, `stable_gene_id`. |
| [class_input_panelEligibility.csv](class_input_panelEligibility.csv) | Panel eligibility. Fields include `dataset`, `family`, `program`, `supplied_genes`. |
| [class_input_sourceSControlNmf.csv](class_input_sourceSControlNmf.csv) | S control NMF. Fields include `dataset`, `family`, `program`, `genes`. |
| [class_input_sourceSControlNmfStability.csv](class_input_sourceSControlNmfStability.csv) | S control NMF stability. Fields include `dataset`, `n_s_controls`, `n_half_a`, `n_half_b`. |
| [class_input_wesselsMemberships.csv](class_input_wesselsMemberships.csv) | Wessels memberships. Fields include `role`, `family`, `program`, `stable_gene_id`. |

## Data arrays and models

| File | Description |
| --- | --- |
| [class_input_norman.npz](class_input_norman.npz) | Norman. Arrays include `targets`, `target_a`, `target_b`, `folds`. |
| [class_input_wessels.npz](class_input_wessels.npz) | Wessels. Arrays include `targets`, `target_a`, `target_b`, `folds`. |
