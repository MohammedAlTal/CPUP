# How to read a single-target response

The [team review table](../../stats/panel_shift/panel_shift_reviewTable.csv) combines marker selection, reasons for each decision, biological interpretation, curation priorities and measurements from both screens. The [biology report](panel_plans_sharedProgramReview.md) lists all 39 candidates.

| Matrix | Target rows | Program columns | Numeric scores |
|---|---:|---:|---:|
| [Norman K562 activation](../../stats/panel_shift/panel_shift_normanSingleScores.csv) | 105 | 39 | 3,990 |
| [Wessels THP-1 knockdown](../../stats/panel_shift/panel_shift_wesselsSingleScores.csv) | 26 | 39 | 988 |

The [marker-by-program weights](../../stats/panel_shift/panel_shift_markerProgramWeights.csv) give the exact calculation for every program. Multiplying the marker-level log shifts by these weights reconstructs the 4,978 measured scores.

Each row in the target matrices is a gene perturbed on its own. Each column uses the same retained markers in both screens. Positive values mean marker RNA increased on average relative to the matching S controls. Zero is a valid result. TGFβ–SMAD is empty throughout because only three markers qualified. Row names, sample sizes and interventions differ between screens.

## Calculation

Norman contributes 47,269 singly perturbed cells and 2,425 reference controls. Wessels contributes 2,146 supported single-knockdown cells and 142 reference controls. Within a condition, pool marker counts and normalize by full expression-library counts to units of CPM. Weight the control CPM from each lane by the condition’s share of RNA from that lane. For each marker, calculate log₂[(condition CPM + 0.05) / (matched control CPM + 0.05)]. Average over retained markers with equal weights. [Norman target support](../../stats/panel_shift/panel_shift_normanTargetSupport.csv) · [Wessels target support](../../stats/panel_shift/panel_shift_wesselsTargetSupport.csv)

## Can we repeat the measurement?

For each of ten partitions, split singles and controls into disjoint halves. Rank the targets by their program response in each half, then correlate the two rankings. Across the 38 scorable programs, the median of the program-specific median Spearman correlations was **0.768 in Norman and 0.408 in Wessels**. These estimates describe technical sampling stability in each screen.

| Program | Norman median ρ | Wessels median ρ | Interpretation |
|---|---:|---:|---|
| Cytosolic ribosomal transcripts | 0.939 | 0.882 | Rankings were repeatable on both screens. Check the relatively small native shifts alongside rank agreement. |
| Glycolytic enzymes | 0.927 | 0.332 | The same markers gave less stable rankings in the smaller knockdown screen. Cell support, noise and target response range merit review. |
| AP-1 immediate-early transcripts | 0.525 | −0.210 | The Wessels halves disagreed on ordering. A negative repeatability estimate measures disagreement between technical rankings. |

![Measured technical repeatability for all shared candidates](../../stats/panel_shift/panel_shift_singleTargetRepeatability.png)

The [Run All notebook](../../books/panel_specs/panel_specs_sharedManualPrograms.ipynb) reconstructs the 4,978 full scores using committed aggregates. The [scoring CLI](../../codes/panel_shift/panel_shift_scoreSharedPrograms.py) reproduces the measurements from raw counts and the Wessels feature annotation. The [manifest](../../stats/panel_shift/panel_shift_manifest.json) records selections, program-definition hash and result hashes.

[Planning index](../README.md)
