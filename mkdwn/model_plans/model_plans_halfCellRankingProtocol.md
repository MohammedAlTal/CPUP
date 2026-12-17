# Ranking Norman programs by repeatable departures

## Candidates and measurements

Freeze the 192 signed responses from the earlier scale check: 115 above and 77 below addition, among the same 104 Norman development pairs and 32 primary programs. A response is one gene pair and one program. Every program has 104 opportunities. Each candidate exceeded four program- and fold-specific cutoffs in its recorded direction, one for each combination of additive rule (log2 or linear CPM) and readout (mean marker log2 shift or mean marker CPM shift). [Named candidates](../../stats/shift_scale/shift_scale_primaryPersistent.csv) · [Scale comparison](model_plans_normanAdditionScales.md)

Reuse the earlier cell split (seed 4480). Split each single, each development double and the S and D reference controls within condition and lane. In each half, use that half's cells and reference RNA throughout, including the parent estimates and both forecasts. Apply the original marker weights, offset, zero boundary, and original full-single scaling factors. Both halves contribute cells to the earlier pooled candidate list. This is a technical repeatability experiment in the same screen.

## Primary decision and rank

1. Compute the **measured minus expected** RNA response under each of the four rule–readout combinations, separately in halves A and B.
2. A candidate passes when all eight values exceed their corresponding **original magnitude cutoffs** in the candidate's recorded direction. Equality fails the size criterion. Keep status for one qualifying half, neither qualifying half and sign agreement without sufficient magnitude. The original cutoff for a pair came from the other four development folds.
3. Rank programs by the number of original candidates passing both halves, divided by 104. Use shared competition ranks for equal counts and alphabetize ties for display. Also report the number passing divided by the number nominated, and counts above and below. This separates how often a program has a repeatable departure from how often a particular program's nominations survive splitting.

## Sensitivity checks

- **Cell allocation.** Repeat exactly the same decision for seeds 4480 through 4489. Record how many splits each candidate passes, each program's distribution of counts, and candidates passing at least eight of ten splits. These allocations reuse cells and are not ten biological replicates.
- **Half-sized reference distributions.** Per half, program and readout combination, recalculate the 90th percentile of absolute residuals on the other four pair folds. Check how many nominated responses pass both halves with these cutoffs. The half-cell estimates may have wider error distributions.
- **Selection in separate cells.** Starting from all 3,328 pair–program responses, select strict signed events in A alone and look for the same four-way event in B. Repeat in reverse, using the half-specific training-fold cutoffs. Report discovery and repeat counts in each direction. This check avoids conditioning on the earlier 192 nominations.
- **Shared perturbation parents.** Omit each parent and every pair that contains it from the fixed primary calls, then recompute program ranks. This describes sensitivity to the composition of the tested pairs.

The comparison is descriptive. A response below a cutoff remains inconclusive for biological additivity. The historical Norman test pairs and Joung outcomes are outside this analysis.
