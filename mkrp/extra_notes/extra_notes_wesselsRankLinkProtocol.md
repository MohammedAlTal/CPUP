# Wessels knockdown replication of the Norman ranks and links

Freeze the following rules before calculating the new 32-program Wessels double outcomes. Earlier Wessels work on different sets of programs and panel curation were already known. The two screens differ in cell line, perturbation mode and targeted genes. Compare program-level patterns across each screen’s own perturbations.

## Measurements

- Use the 32 primary shared-manual-v2 endpoints with identical stable gene IDs and marker weights. Retain the existing 136 eligible Wessels gene pairs, their five folds, the 26 supported singles, and the disjoint S and D neutral control pools. Keep T outside the evaluation. Use the 20,631 endogenous features for library size and lane-matched CPM. Use the Norman marker-level log2 and linear-CPM expectations, 0.05 CPM pseudocount and zero floor before aggregation. Normalize by the appropriate full-single RMS calculated in Wessels.
- Construct one pooled measurement and ten disjoint A/B cell partitions, using the established Wessels seeds 4500–4509 and 4500 as reference. Stratify within condition, guide construct and lane, including controls. Reuse a single parent partition across all pairs containing that parent. Build the parent shifts, double response and reference controls separately in each half.

## Rank the programs

1. For each program, held-out pair fold and rule–readout combination, estimate the 90th percentile of absolute pooled residuals across pairs in the other four Wessels folds. Four combinations cover the two additive rules and the two RNA readouts. Keep full precision, strict greater-than comparisons and a common sign.
2. At the reference split a pooled nomination repeats when both halves clear all four pooled cutoffs in its original direction. Rank programs by repeated calls per 136 eligible pairs, with equal counts sharing the minimum rank. List nominated, above, below, fraction, number recurring in at least eight partitions and Norman values per 104. Compare the rank orders descriptively. Percentile cutoffs are screen-relative.

## Check the 29 links

1. Take all eligible split-cell links and their signs from the frozen Norman result. For these 29 only, compute cross-half Spearman correlations across all 136 Wessels pairs in both orientations for each rule–readout combination. A link repeats if all eight correlations agree with the Norman sign and have magnitude at least 0.35 in the reference partition and at least eight of ten partitions. Report failures, opposite-sign evidence and split counts. Keep the weakest signed strength distinct from a representative single correlation.
2. Some Wessels gene pairs were measured using both Cas13 guide orders. Use the prespecified 86 pairs with at least 30 double cells in each order for a technical check. Compare the two whole guide orders with disjoint parent and control halves at seed 4500. Repeat after exchanging which guide order gets which parent and control half. Apply the same eight signed correlation cutoffs. The fixed-order check has one pair of guide orders. Separately rerun the ordinary split-cell links on the same 86 pairs to distinguish a change of subset from a change of measurement.
3. On the 86 pairs check whether pooled Wessels nominations also exceed their inherited 136-pair training-fold cutoffs with both guide orders. Report denominators and keep this sensitivity separate from the primary rank. For each program report the agreement of its log-additive RNA departures across ordinary halves and across guide orders as context for a weak or missing edge.

The screens contribute distinct panels of perturbation targets. No individual Norman gene pair is expected to match a Wessels pair. A repeated signed association concerns the measured program departures. Effect-size thresholds and repeated partitions do not provide significance tests or independent biological replicates. Joung outcomes are outside the experiment.

## Frozen inputs

| Artifact | SHA-256 |
|---|---|
| [Primary program register](../../stats/panel_fixed/panel_fixed_endpoints.csv) | `a66a1c7951c3d59750577ba81f14eee91752ce6982f98adb14f2c79f151b6d5b` |
| [Marker register](../../stats/panel_fixed/panel_fixed_markers.csv) | `6f0f30e3410e425e2c5760f956dd90d4c6e898aec0f5f37abd9f58ce030aa030` |
| [Wessels eligibility and folds](../../stats/knock_fixed/knock_fixed_pairs.csv) | `f7377a30ea2a9e571dea0284e0708fb950b6843c7e6aaed07fd069d68326b0b3` |
| [Norman program ranks](../../stats/assay_split/assay_split_programRanking.csv) | `2dec96ad0520c58e2242711db8e824cf4f938536a3badbb62e72efe8c86b6ee9` |
| [Norman network archive](../../stats/assay_split/assay_split_networksNetworkEdges.csv) | `96971053953e59e7fa5f103fd0f73e63d26e4f89a81482cd8705d9bd34724858` |
