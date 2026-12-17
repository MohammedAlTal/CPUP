# Do the recovered responses form a reproducible program network?

**Four RNA correlations recur in both screens. None of the 28 links has enough evidence for a reproducible interaction between programs.** The strongest example connects spliceosome and chaperone transcripts. The two readouts moved together within each Wessels array, yet measuring the endpoints in different arrays gave much weaker agreement. The same pair of perturbations rarely produced recovered large responses in both programs.

[Design and thresholds](../model_notes/model_notes_residualNetwork.md) · [Run All notebook](../../books/resid_links/resid_links_residualNetworks.ipynb) · [All 28 links](../../stats/resid_links/resid_links_edges.csv) · [Biological review](../panel_notes/panel_notes_residualNetworkEvidence.md) · [All five figures as PNG and SVG](../../stats/resid_links/README.md)

## How to read the networks

For one gene, the residual is the observed double response minus the two single responses on that screen's expression scale. For a program, we average those residuals over its markers. We separately average the partner model's signed ranking scores. A link is a Spearman correlation across unique pairs between two programs. Positive values mean that the two programs tend to rank the same perturbations high or low relative to addition. Both residuals can be negative. The sign cannot identify activation, inhibition or causal direction.

The two screens share 633 of the 1,000 readout genes. We removed five direct targets from the common universe. The original G1/S program retained zero of its four markers in either archive. Only glycolysis met the four-marker floor in both. We therefore selected eight [matched programs](../../stats/resid_links/resid_links_coverage.csv) with 177 disjoint markers from the manual lists using marker coverage and biological review. We did not use the registry's outcome-derived usability flag. The network is enriched for abundant housekeeping transcripts. It cannot represent all K562 or THP-1 biology.

We averaged signed predictions from repeated held-out appearances before scoring. Every constituent model excluded that query double from its training set. Norman contributes 122 distinct pairs from 310 appearances across the five published splits. Wessels contributes 86 held-out pairs with both array orientations. We did not use the original project's 27-pair test outcomes. Some target names overlap between that earlier study and the public benchmark. [Gene-level study and sample provenance](score_notes_interactionRetrieval.md)

## What repeated across screens?

Ten links had the same sign and magnitude of at least 0.30 across the two prediction networks and three measured networks. Four also kept their sign in all five networks after removing one parent at a time, omitting one marker at a time, and subtracting each pair's median over the other 823 genes. The deletion checks keep predictions fixed. The four displayed links were selected using these same data, so their high correlations are descriptive.

| Program pair | Norman measured | Predicted | Wessels array 1 | Array 2 | Predicted | Crossed 1 → 2 | Crossed 2 → 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Spliceosome / chaperones | .898 | .926 | .621 | .728 | .693 | .094 | .215 |
| Complex I / complexes III and IV | .897 | .907 | .717 | .684 | .591 | .063 | .173 |
| Glycolysis / chaperones | .883 | .946 | .413 | .601 | .602 | −.203 | .023 |
| Proteasome / spliceosome | .702 | .755 | .349 | .559 | .640 | −.131 | .010 |

The crossed columns identify which array supplies the first and second program in each row. They describe sample assignments, with no biological direction implied. The gold outlines in both figures indicate independent protein assembly studies. [Read what each study actually supports](../panel_notes/panel_notes_residualNetworkEvidence.md).

![Norman network with measured and predicted correlations](../../stats/resid_links/resid_links_figuresNorman.png)

![Wessels network with independent readout check](../../stats/resid_links/resid_links_figuresWessels.png)

## Why the stronger test failed

Wessels array 1 uses the single responses also supplied to the predictor. Array 2 uses distinct single cells and controls. Within an array, both programs can respond together to sampling noise, the same expression denominator, cell state, or a broad stress response. Crossing the measurements asks if the same perturbations keep driving the link after those shared measurements are separated. The arrays are technical readouts from one screen and differ in guide orientation. Genuine orientation-specific biology and measurement noise can both reduce agreement.

- **Graph shape.** The two within-array networks agreed in sign for 21 of 28 edges. The rank correlation of their 28 edge strengths was 0.616.
- **Individual perturbations.** Median agreement for the same program measured in the two arrays was 0.082. Only spliceosome transcripts exceeded 0.30. No edge reached 0.30 with the same sign in both crossed comparisons. The median of the 28 averaged crossed correlations was −0.007.
- **Marker specificity.** We jointly shuffled genes within 16 abundance and single-response dispersion strata 1,999 times. Each shuffle preserved gene identities across views, panel sizes and disjointness. The strongest link, spliceosome / chaperones, had a minimum same-sign correlation of 0.621 across the five networks. Its matched fraction was 0.023 for this link alone and 0.1475 after comparing to the strongest of 28 links in each shuffle. No link passed the 0.05 screen. These are conditional reference fractions for matched gene assignments. They do not capture independent biological replication or model-training variability.

![Within-array and crossed correlation matrices](../../stats/resid_links/resid_links_figuresArrays.png)

## Were the same large gene responses recovered?

For this separate question, we called the top 4% of absolute signed scores across all 1,000 genes per screen, before restricting to markers. This budget mirrors training prevalence and carries no false discovery guarantee. A recovery must be a labeled event with the correct residual sign. Norman uses the published gene-level boundary. Wessels requires both arrays to exceed their training-derived threshold with the same sign. A pair supports an edge only when we recover at least one gene from **each** program under that double.

| Evidence among 177 markers | Norman | Wessels |
|---|---:|---:|
| Labeled gene–pair events | 765 | 13 |
| Calls among markers | 609 | 311 |
| Signed recoveries | 256 | 8 |
| Distinct genes recovered | 43 | 5 |
| Pairs with labels in at least two programs | 52 | 2 |
| Pairs with recoveries in at least two programs | 25 | 0 |
| Links with joint recovery in at least five pairs | 22 | 0 |

The eight Wessels hits came from eight different perturbation pairs. All three chaperone labels involved HSP90AB1. Only MED19 + MED22 and SSRP1 + VPRBP had measured positives in multiple programs. For the first pair the model recovered SNRPG and missed HSP90AB1. For the second it recovered HSP90AB1 and missed LSM5. This explains how the model could recover both programs somewhere in the screen while never recovering them together. The Wessels event counts are too small to exclude a true relationship. [Inspect every marker call and positive](../../stats/resid_links/resid_links_events.csv)

## How did the models compare?

Each model contributes all 28 correlations. Edge error is the mean absolute difference between predicted and measured correlations. Node agreement is the median over eight within-program correlations between predicted and measured rankings of pairs. For Wessels, use the separate second measurement as the main comparison.

| Predictor | Norman edge error ↓ | Norman node ρ ↑ | Wessels edge error ↓ | Wessels node ρ ↑ |
|---|---:|---:|---:|---:|
| Partner weighting | .175 | **.619** | .179 | .218 |
| Both singles | .153 | .468 | **.176** | **.301** |
| Gene-wise ridge | **.142** | .474 | .201 | .253 |
| No change | .175 | .408 | .240 | .259 |

The partner model ranked individual Norman program departures well. Ridge reproduced their correlations more accurately. The no-change residual is the negative parent sum, so it can reproduce structure even when predicting no expression change. The small Wessels differences between partner weighting and both singles are descriptive. [All model scores](../../stats/resid_links/resid_links_models.csv) · [Node scores](../../stats/resid_links/resid_links_nodes.csv)

![Direct event recovery and model comparison](../../stats/resid_links/resid_links_figuresEvidence.png)

## Separate check of the original four programs

We returned to the original, higher-coverage measurements on **104 Norman development pairs**. Each of the 300 existing cell resamples used its own double and both of its own single measurements. We recomputed all six residual correlations on every resample. G1/S and glycolysis moved together (+0.383). MHC-I and glycolysis had the strongest inverse link (−0.496). Four correlations retained their sign across every resample. All six retained their sign after omitting each of 70 distinct parents in turn. The ranges quantify cell sampling conditional on these perturbations. This analysis shares a screen with the retrieval experiment and does not validate the eight-program predictions. [All six estimates and ranges](../../stats/resid_links/resid_links_originalPrograms.csv)

![Four original programs and resampling ranges](../../stats/resid_links/resid_links_figuresOriginal.png)

## Independent reviews and reproduction

Independent statistical, biological and data reviews checked marker eligibility, complex annotation, repeated queries, sparse labels and the crossed measurements. Separate calculations reproduced all 28 crossed comparisons, the signed hit identities, the matched maximum statistics and the original four-program correlation estimates. One review caught duplicated event summaries on comparator rows. The corrected node table leaves those counts blank outside the partner model's primary rows. The event columns for Wessels always use joint labels. [Verification tests](../../tests/model_tests/model_tests_departureNetworks.py)

Run the [offline CPU notebook](../../books/resid_links/resid_links_residualNetworks.ipynb) with the Python packages installed or execute the commands below from the project root. The notebook includes compact inputs, saved predictions and comparator summaries. It recomputes the network analyses, cell-resample checks and plots. It can install missing packages when online.

```sh
python -m pip install -e '.[retrieval]'
cpup-residual-networks
cpup-residual-figures
```

With the local source registry available, `cpup-residual-networks --refresh` re-extracts the manual definitions and refits the comparator models. We verified partner-score parity on all ten splits. The [input receipt](../../stats/resid_links/resid_links_manifest.json), [marker assignments](../../stats/resid_links/resid_links_markers.csv), [per-pair profiles](../../stats/resid_links/resid_links_profiles.csv), [split estimates](../../stats/resid_links/resid_links_normanSplits.csv), [stability checks](../../stats/resid_links/resid_links_stability.csv) and [shuffle maxima](../../stats/resid_links/resid_links_nullMaxima.csv) are included for review.

**Presentation recommendation.** Use the spliceosome–chaperone example to show why similar networks can be misleading. Present the original four-program results as technical stability evidence. Keep the matched links as biological hypotheses until a new screen can independently reproduce the pair-level departures.
