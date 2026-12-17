# Results and figures

Saved measurements, predictions, model comparisons and figures are grouped by experiment. The report identifies the analyses used for its main conclusions.

[Repository guide](../README.md) · [Revised manuscript](../paper/study_paper/study_paper_report.pdf)

The original Norman comparison uses 27 held-out pairs. The expanded cross-screen analysis uses 32 shared manual programs. Program associations and perturbation-pair forecasts answer different questions.

Read the [27-pair Norman results](model_tests/README.md) for the original forecast, the [Wessels replication](knock_score/README.md) for the knockdown comparison, and the [program-link replication](knock_check/README.md) for the follow-up on the 32 programs.

## Cohorts, controls and program measurements

| Folder | What you can find here |
| --- | --- |
| [Frozen Norman split](pairs_split/README.md) | Identify which perturbation pairs enter development and held-out evaluation. |
| [Marker coverage](panel_cover/README.md) | Check which candidate markers can be measured in the screen. |
| [Norman cohort audit](assay_audit/README.md) | Cell and condition counts that establish the eligible Norman cohort. |
| [Norman–Wessels shared programs](panel_shift/README.md) | Review the shared manual definitions and their measurable markers across both screens. |
| [Original held-out RNA measurements](tests_shift/README.md) | Measured outcomes used to score the original Norman models on the 27 held-out pairs. |
| [Panel expansion audit](scope_check/README.md) | Coverage and eligibility checks for the expanded candidate program panels. |
| [Program registry](panel_atlas/README.md) | Registered program definitions and their supporting metadata. |
| [Shared-panel freeze](panel_fixed/README.md) | Record the rules and marker decisions for the shared Norman–Wessels panel. |
| [Shared-program definitions](panel_specs/README.md) | Cross-screen names, marker lists and eligibility decisions for the shared programs. |
| [Single-perturbation responses](genes_shift/README.md) | Measure program changes after one gene is perturbed. |
| [Wessels cell counts](knock_count/README.md) | Screen-level counts for Wessels knockdown data. |
| [Wessels single knockdowns](knock_genes/README.md) | Single-target measurements used for knockdown-pair predictions. |
| [Wessels split and settings](knock_fixed/README.md) | Frozen Wessels eligibility and evaluation definitions. |

## Single-to-double prediction

| Folder | What you can find here |
| --- | --- |
| [Development-set addition](train_addit/README.md) | Evaluate the sum of the single-gene responses on observed Norman development pairs. |
| [Development-set ridge correction](train_ridge/README.md) | Fit and evaluate the ridge correction out of fold on the Norman development pairs. |
| [Errors by response direction](error_signs/README.md) | Locate errors by the directions of the parent responses and the observed departure from addition. |
| [Linear and log-scale addition](shift_scale/README.md) | Compare the sum of the two single perturbations on linear CPM and log₂ RNA scales. |
| [Nonlinear program forecasts](model_trees/README.md) | Compare a small nonlinear model with the calibrated additive model. |
| [Original Norman held-out predictions](model_tests/README.md) | Predictions, errors and program relationships on the 27 held-out Norman pairs. |
| [Original Norman model freeze](model_fixed/README.md) | Frozen settings selected before opening the original 27 Norman test pairs. |
| [Program-feature ablation](input_terms/README.md) | Compare contributions from the sum, difference and product of the parent responses. |
| [Reproducibility of program departures](assay_split/README.md) | Rank the 32 shared Norman programs by agreement across independent cell halves. |
| [Training with cell halves](split_train/README.md) | Compare training with same-half and opposite-half single-perturbation measurements. |
| [Variable-variance model](noise_score/README.md) | Compare prediction error and uncertainty calibration against fixed variance. |
| [Variance measurements](noise_input/README.md) | RNA measurements used in the variable-variance model. |

## Networks, replication and hidden programs

| Folder | What you can find here |
| --- | --- |
| [Comparison of measured panels](assay_score/README.md) | Identify which panel predicts each hidden program group most effectively. |
| [Cross-panel evaluation](panel_score/README.md) | Assess the gain from measuring a panel in the double perturbation. |
| [Cross-panel inputs](panel_input/README.md) | Pair the observed program measurements with outcomes scored in separate cells. |
| [Cross-panel prediction](panel_model/README.md) | Predict other programs after measuring one panel in a double perturbation. |
| [Edge stability](links_check/README.md) | Recorded checks of how consistently program relationships appear. |
| [Graph model evaluation](graph_check/README.md) | Compare measured graphs with rewired and no-graph controls on matched outcomes. |
| [Graph-guided prediction](graph_guide/README.md) | Assess whether program relationships help predict hidden outcomes. |
| [Graph-regularized forecasts](panel_graph/README.md) | Compare the measured-panel prediction model with its no-graph and rewired-graph controls. |
| [Inputs for rotating measured panels](assay_input/README.md) | Hold the marker and cell budgets fixed while rotating the measured panel. |
| [MED24 with other partners](med24_group/README.md) | Compare the ribosome-biogenesis response across MED24 partners and guide orders. |
| [Measurement-error-aware networks](noise_model/README.md) | Compare residual networks with and without adjustment for measurement error. |
| [Mediator marker follow-up](media_trace/README.md) | Trace stable Wessels Mediator responses to their constituent markers. |
| [Models with rotating measured panels](assay_model/README.md) | Fit hidden-program predictions for each choice of measured panel. |
| [Networks of nonadditive responses](resid_links/README.md) | Estimate relationships between programs using RNA shifts left after addition. |
| [Pairs within Mediator](media_pairs/README.md) | Compare ribosome-biogenesis responses across knockdowns of Mediator subunits. |
| [Program correlations](score_links/README.md) | Estimate associations between RNA-based program scores. |
| [Reciprocal-guide comparison](guide_score/README.md) | Compare predictions across guide orders and mixed-guide cells. |
| [Reciprocal-guide forecasts](guide_model/README.md) | Fit measured-panel forecasts across Wessels guide orders. |
| [Reciprocal-guide inputs](guide_input/README.md) | Arrange Wessels pair outcomes by guide order for the panel comparison. |
| [Shared-program knockdown replication](knock_check/README.md) | Check which Norman program relationships recur in Wessels. |
| [Wessels replication](knock_score/README.md) | Assess shared program responses under RNA knockdown in THP-1 cells. |

## Expanded panels and feature controls

| Folder | What you can find here |
| --- | --- |
| [Biological versus random panels](match_score/README.md) | Quantify the gain beyond matched random features. |
| [Contributions to co-response gain](joint_trace/README.md) | Identify which Norman programs and perturbation targets contribute to the co-response result. |
| [Five-family comparison](class_score/README.md) | Compare the families on a common set of hidden RNA outcomes. |
| [Gene-grouping comparison](genes_score/README.md) | Evaluate genuine co-response panels against shuffled memberships. |
| [Gene-grouping control](genes_group/README.md) | Shuffle selected genes among equal-sized panels to isolate the value of their original grouping. |
| [Historical family comparison](class_prior/README.md) | Earlier outputs retained for the provenance of the five-family comparison. |
| [Inputs for the five panel families](class_input/README.md) | Marker membership and measured features for the five biological definitions of a program. |
| [Matched random panel inputs](match_input/README.md) | Construct random-feature controls matched to the biological panels. |
| [Models for the five panel families](class_model/README.md) | Compare ridge, the repeatability-weighted ensemble and reference models across families. |
| [Models with random panels](match_model/README.md) | Fit the same model comparisons with matched random gene panels. |
| [Norman gene-selection comparison](ranks_score/README.md) | Evaluate the two gene-selection rules under whole-target holdout. |
| [Norman gene-selection control](genes_ranks/README.md) | Compare high-variance genes with genes near co-response cluster centers. |
| [Registered-panel forecasts](atlas_score/README.md) | Evaluate prediction using the registered program definitions. |
| [Wessels gene-selection comparison](ranks_knock/README.md) | Evaluate gene selection for knockdown pairs under whole-target holdout. |
| [Wessels gene-selection control](knock_ranks/README.md) | Compare high variance and co-response cluster-center selection in Wessels. |
| [Whole-target evaluation](split_score/README.md) | Assess predictive gain when the evaluation target is entirely unseen. |
| [Whole-target holdout](genes_split/README.md) | Exclude a perturbation target from both panel construction and model training. |

## Screen transfer and local adaptation

| Folder | What you can find here |
| --- | --- |
| [Adaptation with local doubles](local_adapt/README.md) | Compare transferred, locally trained and additive models as local training data increase. |
| [Cell-cycle and DNA-repair transfer](cycle_adapt/README.md) | Decompose transfer recovery across the individual cell-cycle and DNA-repair programs. |
| [Cross-screen transfer](trans_model/README.md) | Train on one screen and predict on the other for the common hidden programs. |
| [Cross-screen transfer comparison](trans_score/README.md) | Compare transfer from Norman to Wessels and from Wessels to Norman. |
| [Perturbation-pair influence on repair](pairs_trace/README.md) | Identify Norman pairs influencing the HR/Fanconi and DNA-replication-fork estimates. |
| [Recovery by program group](group_adapt/README.md) | Estimate the number of local double perturbations needed to recover predictive performance by group. |

## Benchmarks, extensions and evidence checks

| Folder | What you can find here |
| --- | --- |
| [Adamson triple perturbations](three_genes/README.md) | Exploratory test of third-order responses in the Adamson screen. |
| [Checks on departure calls](event_check/README.md) | Verify thresholds, splits and outputs for program-level departure prediction. |
| [Early publication figures](study_plots/README.md) | Earlier figure set for the original Norman pair forecasts and representation experiments. |
| [External expression data](donor_assay/README.md) | Supporting measurements from external expression data. |
| [Joung metadata audit](joung_audit/README.md) | Document controls and perturbation metadata for a future evaluation. The double outcomes remain sealed. |
| [Manuscript evidence checks](study_check/README.md) | Trace numerical report claims to saved analysis outputs. |
| [Marker-masking experiment](genes_masks/README.md) | Remove program markers or matched random genes and compare representation measurements. |
| [Perturbation dosage](doses_assay/README.md) | Supporting analysis of external dosage evidence. |
| [Predicting program departures](event_score/README.md) | Assess precision, recall and event prevalence for departures from addition. |
| [Published benchmark comparison](bench_score/README.md) | Score methods under the benchmark’s own data definitions and evaluation protocol. |
| [RNA and PCA validation](embed_basis/README.md) | Compare direct RNA program measurements with PCA-derived predictions. |
| [Recovery of nonadditive genes](event_ranks/README.md) | Evaluate retrieval of gene responses that depart from the additive prediction. |
| [Replication controls](knock_nulls/README.md) | Reference comparisons used to interpret replication results. |
| [Replication evidence atlas](knock_plots/README.md) | Consolidated replication evidence and supporting outputs. |
| [SHERLOCK comparison](bench_sherl/README.md) | Compare methods under the specified SHERLOCK evaluation. |
| [scGPT representations](embed_scgpt/README.md) | Assess program readout from pretrained scGPT cell embeddings. |
