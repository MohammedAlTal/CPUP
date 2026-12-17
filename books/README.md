# Analysis notebooks

Open the notebook for the experiment you want to review. Check its first code cells for the inputs it expects before using Run All.

[Repository guide](../README.md)

Open a notebook in this cloned repository and choose **Run All**. The 33 notebooks that use historical relative paths open a temporary working copy for the lifetime of the kernel. To retain files written by those notebooks, run `python ships/local_tools/cpup_run_study.py ../cpup-work` from the repository root and open the notebook in that persistent working copy. The [path index](../ships/paths_table/cpup_path_index.tsv) lists the notebook names in that copy.

## Contents

| Folder | What you can find here |
| --- | --- |
| [Additive and nonlinear terms](input_terms/README.md) | Review feature ablation, response directions, nonlinear models and the additive scale. |
| [Cross-panel program forecasts](panel_graph/README.md) | Review hidden-program prediction, graph constraints and measured-panel comparisons. |
| [Early publication figures](study_plots/README.md) | Earlier figure set for the original Norman pair forecasts and representation experiments. |
| [Frozen Norman split](pairs_split/README.md) | Identify which perturbation pairs enter development and held-out evaluation. |
| [Gene selection and matched panels](genes_ranks/README.md) | Compare co-response, variance and matched-control feature choices. |
| [Independent cell halves](assay_split/README.md) | Review split-half responses and alternative training measurements. |
| [Marker-masking experiment](genes_masks/README.md) | Remove program markers or matched random genes and compare representation measurements. |
| [Measurement-error-aware networks](noise_model/README.md) | Compare residual networks with and without adjustment for measurement error. |
| [Mediator follow-up](media_pairs/README.md) | Inspect multiple Mediator pair knockdowns, guide orders and marker contributions. |
| [Networks of nonadditive responses](resid_links/README.md) | Estimate relationships between programs using RNA shifts left after addition. |
| [Norman development addition](assay_count/README.md) | Measure agreement between observed double responses and the sum of the parent activations. |
| [Panel construction and coverage](panel_specs/README.md) | Review original markers, the cross-screen manual panel and the five candidate program families. |
| [Predicting program departures](event_score/README.md) | Assess precision, recall and event prevalence for departures from addition. |
| [Prepare the K562 review inputs](study_tools/README.md) | Prepare the original K562 program-review inputs. |
| [Program correlations and graph models](score_links/README.md) | Review estimated program relationships and graph-guided models. |
| [RNA and PCA validation](embed_basis/README.md) | Compare direct RNA program measurements with PCA-derived predictions. |
| [Recovery of nonadditive genes](event_ranks/README.md) | Evaluate retrieval of gene responses that depart from the additive prediction. |
| [Repeatability-weighted ensemble](blend_model/README.md) | Fit weights on development data and compare the components of the original ensemble. |
| [Replication and benchmarks](bench_score/README.md) | Review the external benchmarks and replication controls. |
| [Ridge prediction](model_ridge/README.md) | Fit and evaluate corrections to the additive single-gene baseline. |
| [Single-perturbation responses](genes_shift/README.md) | Measure program changes after one gene is perturbed. |
| [Transfer and adaptation](trans_score/README.md) | Compare transfer between screens, adaptation with local pairs and the groups driving differences. |
| [Variable-variance model](noise_score/README.md) | Compare prediction error and uncertainty calibration against fixed variance. |
| [Wessels replication](knock_score/README.md) | Assess shared program responses under RNA knockdown in THP-1 cells. |
| [scGPT representations](embed_scgpt/README.md) | Assess program readout from pretrained scGPT cell embeddings. |
