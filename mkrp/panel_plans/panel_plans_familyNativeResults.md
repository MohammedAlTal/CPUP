# Running the core models on every control-qualified panel

The registry has **2,359 dataset-specific definitions**. Norman supplies 753, Wessels 824 and ComboSciPlex 782. A process defined in two screens counts twice. This experiment uses the two genetic perturbation screens. The shared control rule retained **659 of 753 Norman panels (87.5%)** and **660 of 824 Wessels panels (80.1%)** for modeling their own RNA measurements. The separate 32 frozen shared outcomes provide a common basis for comparing families. [Full eligibility register](../../stats/class_input/class_input_panelEligibility.csv) · [Common-outcome ranking](panel_plans_familyForecastResults.md)

## Mean gain on each family’s own RNA panels

Gain means raw addition MAE minus model MAE, in units standardized by each endpoint’s response across singles. Positive values favor the fitted model. The ensemble column uses the repeatability penalty. Native panel scores use all their control-qualified markers. For the common-outcome task, removing the 749 anchor genes left 577 eligible family inputs in Norman and 582 in Wessels.

| Family | Norman passed / supplied | Ridge gain | Ensemble gain | Wessels passed / supplied | Ridge gain | Ensemble gain |
|---|---:|---:|---:|---:|---:|---:|
| Manual | 45 / 51 (88.2%) | 0.0904 | 0.0903 | 41 / 46 (89.1%) | 0.5444 | 0.5442 |
| Hallmark | 50 / 50 (100%) | 0.0920 | 0.0921 | 50 / 50 (100%) | 0.5045 | 0.5032 |
| CollecTRI | 547 / 632 (86.6%) | 0.1315 | 0.1312 | 547 / 706 (77.5%) | 0.6124 | 0.6102 |
| Control NMF | 10 / 10 (100%) | 0.0827 | 0.0836 | 10 / 10 (100%) | 0.4476 | 0.4476 |
| Co-response | 7 / 10 (70.0%) | 0.0802 | 0.0786 | 12 / 12 (100%) | 0.4813 | 0.4813 |

Each number averages held-out pair errors within a program and gives the programs equal weight within their family. Every row uses all 104 Norman or 136 Wessels pairs. In each screen CollecTRI had the largest improvement over addition for its own endpoints. This ranking answers a different question from which family provides the most information about the **same** RNA programs. [Expanded-panel scores, baselines and paired intervals](../../stats/class_score/class_score_developmentOwnPanels.csv) · [Every program](../../stats/class_score/class_score_developmentPanelErrors.csv) · [Historical 27-pair native scores](../../stats/class_score/class_score_historicalOwnPanels.csv)

## Why the size of the gain varies

In Wessels all 660 native endpoints had lower ensemble error than raw addition. Much of that gain was already achievable by calibrating the parent sum. For example, the manual proteasome panel scored **1.706** under addition, **0.313** under calibrated sum and **0.311** under the ensemble. For glycolytic enzymes the same values were **0.817**, **0.667** and **0.673**. Calibration removed most of the proteasome error. The extra model terms slightly worsened the glycolytic forecast relative to calibration. Across Wessels manual panels the ensemble beat calibrated sum on 24 of 41. Large gains over addition alone are weak evidence that a nonlinear interaction was recovered. [Per-program evidence](../../stats/class_score/class_score_developmentPanelErrors.csv)

CollecTRI’s large Wessels gain also coincided with pronounced shrinkage of the raw sum. Its median through-origin calibration slope across panels and training folds was **0.21**, compared with **0.69** in Norman. The registry separates CollecTRI targets into groups with positive and negative annotations. Their scores measure mean target-group RNA. A TF’s biochemical activity requires independent evidence. [Wessels fitted parameters](../../stats/class_model/class_model_wesselsModelFits.csv.gz) · [Norman fitted parameters](../../stats/class_model/class_model_normanModelFits.csv.gz)

## Which definitions entered?

Membership required a unique shared endogenous gene identifier, exclusion of targets from either screen, at least 5% detection and at least 1 pooled CPM in each screen’s designated S controls. Programs needed at least four eligible markers. We read the registry’s screen, family, name and gene-list columns. The supplied condition-wide usable flag had no role. Source lists already underwent upstream curation, so pass rates describe this supplied catalog. The refitted NMF panels used only S controls, keeping the reserved validation-control cells outside factor learning. Fit separately, the ten new factor numbers in each screen are local identifiers. [Eligibility and input counts](../../stats/class_input/class_input_panelEligibility.csv) · [Strict control-NMF memberships](../../stats/class_input/class_input_sourceSControlNmf.csv)

The original project ensemble was already trained on four primary programs. This build extends that model to the full control-qualified register, adds the same-outcome family comparison, and fits and evaluates the same choices separately in Wessels. The [matched random-feature control](panel_plans_matchedRandomFeatureResults.md) evaluates membership on the 32 common outcomes. The [Norman whole-target test](panel_plans_normanWholeTargetResults.md) evaluates co-response ridge on the common RNA outcomes. Independent biological readouts remain open. [Original ensemble](../score_notes/score_notes_v1Test.md) · [Frozen comparison protocol](panel_plans_familyModelProtocol.md) · [Planning map](../README.md)
