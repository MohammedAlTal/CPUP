# Analysis code

Python modules implement the measurements, estimators and comparisons. Follow the module descriptions for the calculation behind a reported value, or use the entry points in the repository guide.

[Repository guide](../README.md)

Use the `cpup-*` commands listed in [pyproject.toml](../pyproject.toml) after installation. The [installation helpers](../ships/local_tools/README.md) map the source files into their importable package.

## Cohorts, controls and program measurements

| Folder | What you can find here |
| --- | --- |
| [Control cells and pooling](assay_ctrls/README.md) | Allocate control pools and check expression support for candidate markers. |
| [Frozen Norman split](pairs_split/README.md) | Identify which perturbation pairs enter development and held-out evaluation. |
| [Norman cohort audit](assay_audit/README.md) | Cell and condition counts that establish the eligible Norman cohort. |
| [Norman data and counts](assay_count/README.md) | Retrieve the published Norman files and inventory the eligible activations. |
| [Norman–Wessels shared programs](panel_shift/README.md) | Review the shared manual definitions and their measurable markers across both screens. |
| [Program registry](panel_atlas/README.md) | Registered program definitions and their supporting metadata. |
| [Shared-program definitions](panel_specs/README.md) | Cross-screen names, marker lists and eligibility decisions for the shared programs. |
| [Single-perturbation responses](genes_shift/README.md) | Measure program changes after one gene is perturbed. |

## Single-to-double prediction

| Folder | What you can find here |
| --- | --- |
| [Development-set addition](train_addit/README.md) | Evaluate the sum of the single-gene responses on observed Norman development pairs. |
| [Errors by response direction](error_signs/README.md) | Locate errors by the directions of the parent responses and the observed departure from addition. |
| [Linear and log-scale addition](shift_scale/README.md) | Compare the sum of the two single perturbations on linear CPM and log₂ RNA scales. |
| [Nonlinear program forecasts](model_trees/README.md) | Compare a small nonlinear model with the calibrated additive model. |
| [Program-feature ablation](input_terms/README.md) | Compare contributions from the sum, difference and product of the parent responses. |
| [Repeatability-weighted ensemble](blend_model/README.md) | Fit weights on development data and compare the components of the original ensemble. |
| [Reproducibility of program departures](assay_split/README.md) | Rank the 32 shared Norman programs by agreement across independent cell halves. |
| [Ridge prediction](model_ridge/README.md) | Fit and evaluate corrections to the additive single-gene baseline. |
| [Variable-variance model](noise_score/README.md) | Compare prediction error and uncertainty calibration against fixed variance. |

## Networks, replication and hidden programs

| Folder | What you can find here |
| --- | --- |
| [Comparison of measured panels](assay_score/README.md) | Identify which panel predicts each hidden program group most effectively. |
| [Cross-panel evaluation](panel_score/README.md) | Assess the gain from measuring a panel in the double perturbation. |
| [Cross-panel inputs](panel_input/README.md) | Pair the observed program measurements with outcomes scored in separate cells. |
| [Cross-panel prediction](panel_model/README.md) | Predict other programs after measuring one panel in a double perturbation. |
| [Estimating program links](graph_links/README.md) | Estimate edges used by the graph-regularized cross-panel model. |
| [Graph model evaluation](graph_check/README.md) | Compare measured graphs with rewired and no-graph controls on matched outcomes. |
| [Graph-regularized forecasts](panel_graph/README.md) | Compare the measured-panel prediction model with its no-graph and rewired-graph controls. |
| [Inputs for rotating measured panels](assay_input/README.md) | Hold the marker and cell budgets fixed while rotating the measured panel. |
| [MED24 with other partners](med24_group/README.md) | Compare the ribosome-biogenesis response across MED24 partners and guide orders. |
| [Measured-panel figures](assay_plots/README.md) | Draw comparisons across the rotated measured panels. |
| [Measurement-error-aware networks](noise_model/README.md) | Compare residual networks with and without adjustment for measurement error. |
| [Mediator marker follow-up](media_trace/README.md) | Trace stable Wessels Mediator responses to their constituent markers. |
| [Models with rotating measured panels](assay_model/README.md) | Fit hidden-program predictions for each choice of measured panel. |
| [Networks of nonadditive responses](resid_links/README.md) | Estimate relationships between programs using RNA shifts left after addition. |
| [Pairs within Mediator](media_pairs/README.md) | Compare ribosome-biogenesis responses across knockdowns of Mediator subunits. |
| [Program correlations](score_links/README.md) | Estimate associations between RNA-based program scores. |
| [Program graph figures](graph_plots/README.md) | Draw the program groups and edges for the cross-panel analysis. |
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
| [Inputs for the five panel families](class_input/README.md) | Marker membership and measured features for the five biological definitions of a program. |
| [Matched random panel features](match_feats/README.md) | Build size-matched comparison panels for the five biological families. |
| [Models for the five panel families](class_model/README.md) | Compare ridge, the repeatability-weighted ensemble and reference models across families. |
| [Models with random panels](match_model/README.md) | Fit the same model comparisons with matched random gene panels. |
| [Norman gene-selection comparison](ranks_score/README.md) | Evaluate the two gene-selection rules under whole-target holdout. |
| [Norman gene-selection control](genes_ranks/README.md) | Compare high-variance genes with genes near co-response cluster centers. |
| [Whole-target evaluation](split_score/README.md) | Assess predictive gain when the evaluation target is entirely unseen. |
| [Whole-target holdout](genes_split/README.md) | Exclude a perturbation target from both panel construction and model training. |

## Screen transfer and local adaptation

| Folder | What you can find here |
| --- | --- |
| [Adaptation with local doubles](local_adapt/README.md) | Compare transferred, locally trained and additive models as local training data increase. |
| [Cell-cycle and DNA-repair transfer](cycle_adapt/README.md) | Decompose transfer recovery across the individual cell-cycle and DNA-repair programs. |
| [Cell-cycle recovery estimates](cycle_score/README.md) | Calculate performance margins and uncertainty for individual cell-cycle programs. |
| [Cell-cycle recovery figures](cycle_plots/README.md) | Visualize transfer recovery for individual cell-cycle and repair programs. |
| [Cross-screen transfer](trans_model/README.md) | Train on one screen and predict on the other for the common hidden programs. |
| [Cross-screen transfer comparison](trans_score/README.md) | Compare transfer from Norman to Wessels and from Wessels to Norman. |
| [Group recovery estimates](group_score/README.md) | Evaluate transfer recovery across six groups of hidden programs. |
| [Group recovery figures](group_plots/README.md) | Plot the local training budget required by each program group. |
| [Local adaptation estimates](local_score/README.md) | Score transferred and locally fitted models across local training budgets. |
| [Local adaptation figures](local_plots/README.md) | Draw learning curves across local training budgets. |
| [Perturbation-pair influence on repair](pairs_trace/README.md) | Identify Norman pairs influencing the HR/Fanconi and DNA-replication-fork estimates. |
| [Recovery by program group](group_adapt/README.md) | Estimate the number of local double perturbations needed to recover predictive performance by group. |
| [Repair-pair influence figures](pairs_plots/README.md) | Show which perturbation pairs contribute most to uncertainty in repair recovery. |

## Benchmarks, extensions and evidence checks

| Folder | What you can find here |
| --- | --- |
| [Adamson triple perturbations](three_genes/README.md) | Exploratory test of third-order responses in the Adamson screen. |
| [Analysis entry points and shared utilities](study_tools/README.md) | Utilities and entry points used across analysis modules. |
| [Checks on departure calls](event_check/README.md) | Verify thresholds, splits and outputs for program-level departure prediction. |
| [Manuscript and publication figures](study_plots/README.md) | Render Norman pair forecasts, measured and predicted program relationships, and representation experiments. |
| [External expression data](donor_assay/README.md) | Supporting measurements from external expression data. |
| [Joung metadata audit](joung_audit/README.md) | Document controls and perturbation metadata for a future evaluation. The double outcomes remain sealed. |
| [Manuscript evidence checks](study_check/README.md) | Trace numerical report claims to saved analysis outputs. |
| [Marker-masking experiment](genes_masks/README.md) | Remove program markers or matched random genes and compare representation measurements. |
| [Perturbation dosage](doses_assay/README.md) | Supporting analysis of external dosage evidence. |
| [Predicting program departures](event_score/README.md) | Assess precision, recall and event prevalence for departures from addition. |
| [Published benchmark comparison](bench_score/README.md) | Score methods under the benchmark’s own data definitions and evaluation protocol. |
| [RNA and PCA validation](embed_basis/README.md) | Compare direct RNA program measurements with PCA-derived predictions. |
| [Recovery of nonadditive genes](event_ranks/README.md) | Evaluate retrieval of gene responses that depart from the additive prediction. |
| [SHERLOCK comparison](bench_sherl/README.md) | Compare methods under the specified SHERLOCK evaluation. |
| [scGPT representations](embed_scgpt/README.md) | Assess program readout from pretrained scGPT cell embeddings. |
