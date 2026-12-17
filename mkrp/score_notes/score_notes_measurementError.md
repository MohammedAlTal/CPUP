# Can measurement correction make the networks more reproducible?

**The estimator reduced error against separately measured links, but the ordering of links became less reproducible.** On Wessels, predicting zero for every link had the lowest error. On the original Norman programs, multiplying every ordinary edge by the same fitted factor performed best. We should keep the proposed estimator as a tested extension and use the simpler controls when presenting the result.

[Analysis design](../model_notes/model_notes_measurementError.md) · [CPU Run All](../../books/noise_model/noise_model_networkMeasurementError.ipynb) · [Nine-method scorecard](../../stats/noise_model/noise_model_figuresAccuracy.png) · [All results](../../stats/noise_model/README.md) · [End-to-end project review](../study_notes/study_notes_findings.md)

## Why measurement error matters here

A program's nonadditive response is the measured double response minus both measured single responses. If we reuse a noisy parent estimate in two residuals, the same error enters both with a minus sign. This can make their agreement look impressive even when a fresh measurement disagrees.

We reconstructed both full Wessels guide-array measurements for the same 86 pairs and eight programs. Median Spearman agreement across programs was 0.812 for the double measurements alone and 0.800 for the two parent sums. It was **0.082 for the residuals with disjoint parents**. Using the first parent estimate on both sides raised it to 0.658. Reusing the second raised it to 0.664. Reusing the average gave 0.510. These are controlled changes to the calculation on the same measured doubles. Differences in guide identity or position can also affect the arrays. [Source screen](https://www.nature.com/articles/s41592-022-01705-x) · [Per-program values](../../stats/noise_model/noise_model_subtraction.csv)

![Effect of shared parent estimates](../../stats/noise_model/noise_model_figuresSubtraction.png)

## How the proposed estimator works

1. For each program, rank the double-minus-singles responses across pairs in each of two disjoint cell groups. Center the rankings and divide each column by its Euclidean norm.
2. Estimate each link twice, using one endpoint in each group and then swapping the groups. Average the two values. This targets co-response that carries across measurements. Shared measurement effects within one group contribute much less directly.
3. Decompose that symmetric matrix into eigenvectors, which represent patterns involving several programs. Keep positive eigenvalues. Recalculate the strength of each pattern after removing every pair involving one parent at a time. A pattern that depends heavily on a particular parent receives less weight.
4. Reassemble the network. We leave the diagonal on its measured scale. Dividing by near-zero or negative self-agreement would make individual links unreliable.

The original part we tested is **using sensitivity to perturbation-parent removal to shrink the positive components of a crossed rank matrix**. Crossing measurements, spectral decomposition and shrinkage are established statistical tools. Related research has evaluated [shrinkage for network reliability](https://pmc.ncbi.nlm.nih.gov/articles/PMC5957759/) and [spurious co-expression from RNA measurement](https://pubmed.ncbi.nlm.nih.gov/37802917/). We make no claim of first use. The [formula](../model_notes/model_notes_measurementError.md) and [implementation](../../codes/noise_model/noise_model_errorEstimates.py) specify the exact extension.

## What the test holds out

Each of 50 allocations, seeds 44810–44859, divided the same cells into four disjoint measurements. One estimate used groups 1 and 2. Groups 3 and 4 supplied an unseen crossed reference. We reversed the roles and averaged both errors. A single parent was partitioned once per allocation and reused consistently across all pairs that contain it.

| Screen | Scope | Measurements |
|---|---|---|
| Wessels THP-1 | 86 double knockdowns, 23 participating parents, eight matched programs, 28 links | 20,592 double cells, 1,950 single cells and 424 controls. Each fit uses both guide arrays. The two halves use distinct cells from each array. At least 7 single cells per target and 15 double cells per pair in each view. |
| Norman K562 | 104 development doubles, four original programs, six links | Repartitioned the 105-single source and the development doubles with their S and D controls. Recomputed lane-matched pseudobulk RNA each time. At least 23 single cells per target and 11 double cells per pair in each view. The earlier 27-pair evaluation stayed closed. |

The Norman comparison uses the original four programs because the public 1,000-gene archive supplies condition means without cell identities. The Wessels comparison uses the same eight matched programs as the [previous network study](score_notes_residualNetworks.md). Measurements, program counts and scales differ across the two screens. Compare models within a screen.

The primary endpoint is **mean squared error over all off-diagonal links against the other half's crossed ranks**. It measures agreement with a noisy technical reference. A second endpoint asks how similarly the two fitted graphs order the links. Its Spearman correlation is undefined for a constant graph. We suppress this average if any allocation lacks a ranking. The 50 allocations reuse the same pairs and cells, so they provide sensitivity checks and cannot be counted as 50 independent experiments.

## Results

| Estimator | Wessels error ↓ | Wessels order ρ ↑ | Norman error ↓ | Norman order ρ ↑ |
|---|---:|---:|---:|---:|
| Current within-view correlations, averaged | .19387 | .773 | .01219 | .911 |
| Crossed ranks | .04848 | −.050 | .01287 | .817 |
| Positive components only | .03431 | .112 | .01215 | .826 |
| Crossed scores scaled to the proposed network size | .02999 | −.050 | .01233 | .817 |
| Proposed parent weighting | .02921 | .121 | .01177 | .839 |
| Within-view scores times one fitted factor | .02760 | Undefined in 41/50 | **.01041** | .911 |
| Zero for every link | **.02276** | Undefined | .02963 | Undefined |

![All nine estimators](../../stats/noise_model/noise_model_figuresAccuracy.png)

**Wessels.** The proposed rule cut error by 84.9% versus the current network and 39.8% versus plain crossing. Yet its error was 28.3% higher than zero. It beat zero in only 4 of 50 allocations. Neither reduced magnitude nor a smaller gap between repeated fits establishes stronger recovery. When we changed the evaluation target back to ordinary within-array correlations, the current estimator scored 0.02738 and the proposed one 0.15424. They estimate different quantities.

**Norman.** The proposed rule lowered error by 3.4% versus the current network and 8.6% versus plain crossing. It beat the current network in 31 of 50 allocations and zero in 47. It beat the single-factor control in only 16. The middle 90% of allocation-level differences versus the current network ranged from −0.00791 to +0.00647. This is descriptive variation across partitions. The relative order of six links was less repeatable after the correction, 0.839 versus 0.911.

**Controls.** The scalar control projects the crossed training edges onto the within-view edges, limiting the factor to [0,1]. On Wessels a fit often set all edges to zero. Its conditional order correlation of 0.784 used only 9 of 50 allocations and should not be ranked against complete estimates. The size-matched control shrinks the entire crossed vector to the proposed off-diagonal length whenever the required factor is below one. It tests whether simply shrinking everything explains the difference. [All summaries](../../stats/noise_model/noise_model_summary.csv) · [Individual allocations](../../stats/noise_model/noise_model_allocations.csv)

## What changed in the actual networks?

The Wessels display uses both complete original arrays. The two strongest previously highlighted links illustrate why separating measurements matters. Spliceosome / chaperones fell from a mean within-array correlation of 0.674 to a crossed score of 0.155 and a weighted score of 0.108. Respiratory complex I / complexes III and IV moved from 0.701 to 0.118 to 0.087. No previously unconfirmed link gains biological validation from this transformation.

![Full Wessels networks](../../stats/noise_model/noise_model_figuresWessels.png)

The four Norman links highlighted in the previous study retained their sign. The original unsplit cells give different magnitudes than the smaller disjoint groups. Compare within, crossed and weighted columns at the same cell depth to isolate the estimator change. For example, MHC-I / glycolysis measured −0.496 on the full data, −0.272 using the ordinary split-cell calculation, and −0.222 after weighting.

![Original Norman network](../../stats/noise_model/noise_model_figuresNorman.png)

## Independent checks

- **Guide orientation and lanes.** Fitting on one Wessels orientation and testing the other gave 0.03528 for the proposed rule versus 0.02975 for zero. Omitting the high-count first lane gave 0.02570 versus 0.02075. Both checks kept all 86 pairs.
- **Influential parents.** We removed all rows involving each parent from the evaluation target while keeping fits fixed. The proposed rule lost to zero for all 23 Wessels deletions and beat it for all 70 Norman deletions. The scalar control remained better for every deletion in both screens. [Parent omissions](../../stats/noise_model/noise_model_omissions.csv)
- **Known truth.** In 200 Gaussian simulations with two shared factors and correlated measurement noise, the proposed rule had the lowest mean error, 0.00405 versus 0.00648 for plain crossing and 0.00746 for scalar scaling. In 200 noise-only simulations, zero was exact and the proposed rule scored 0.00126. The simulation uses independent pair rows, with real parent labels only for the deletion pattern. It omits shared-parent measurement errors and guide biology. Its positive result shows behavior under those assumptions. [Simulation code](../../codes/noise_model/noise_model_errorSimulation.py) · [Every draw](../../stats/noise_model/noise_model_simulation.csv)
- **Independent reconstruction.** Separate review reproduced the Wessels allocations from raw counts with and without the first lane, the complete array networks, all 1,664 Norman residuals in the first allocation and 1,000 held-out losses across five key methods and four settings. The largest discrepancy in those losses was below 5 × 10⁻¹³. Review also caught the incomplete denominator for the scalar rank score. [Regression tests](../../tests/model_tests/model_tests_errorNetworks.py)

## Reproduce

The [Run All notebook](../../books/noise_model/noise_model_networkMeasurementError.ipynb) includes the aggregate partitions and code for scoring, simulation and all four figures. A CPU is sufficient. From a checkout with Python 3.11 or newer, run the following commands.

```sh
python -m pip install -e '.[retrieval]'
cpup-network-errors
cpup-network-error-figures
```

The optional `cpup-network-errors --refresh` rebuilds the aggregate partitions from the verified local Wessels H5AD and the archived Norman development inputs. The [input and output hashes](../../stats/noise_model/noise_model_manifest.json), [all edges](../../stats/noise_model/noise_model_edges.csv), [pattern weights](../../stats/noise_model/noise_model_modes.csv) and [editable figures](../../stats/noise_model/README.md) are saved.

**Recommendation.** Present the technical diagnostic as the main network contribution. Keep ordinary correlations for describing the observed data and report how much of each association carries across disjoint measurements. A stronger biological claim requires independent measurements on fresh combinations. Neither estimator identifies causal direction.
