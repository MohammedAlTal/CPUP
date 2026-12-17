# Cell Programs Under Perturbations (CPUP)

**How well can we predict what two gene perturbations do together from measurements of what each does alone?** A screen of 100 genes has 100 single perturbations but 4,950 possible pairs. CPUP studies which pairs can be understood from their singles and which produce an unexpected RNA response.

We measure a **cell program** by averaging changes in RNA for a fixed set of marker genes. For example, the replication program uses four genes that cells express as they prepare to copy DNA. Its score tells us how the abundance of those transcripts changed relative to control cells. We can check a prediction because both screens measured cells carrying the actual pair. [Read the manuscript](paper/study_paper/study_paper_report.md) · [Read the PDF edition](paper/study_paper/study_paper_report.pdf) · [Supplementary appendix (S1–S11)](paper/suppl_notes/suppl_notes_appendix.md)

## What we found

The Norman screen activated genes in K562 leukemia cells. We used 105 single-gene measurements, trained on 104 pairs and reserved 27 other pairs for the original test. To see whether the approach also worked in a knockdown experiment, we fitted it again in Wessels THP-1 cells. That screen supplied 26 eligible singles and 136 eligible pairs. [Norman study and data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344) · [Wessels study and data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213957)

| Question | Result | Evidence |
| --- | --- | --- |
| Does learning improve on adding the two singles? | On the 27 reserved Norman pairs and four initial programs, adding the single responses gave mean scaled absolute error of **0.6871**. Calibrating that sum gave **0.6127**, and ridge regression gave **0.5853**. Lower error means a prediction closer to the measured RNA. | [Model errors](stats/model_tests/model_tests_modelMetrics.csv) |
| Which part of the model helped? | Across 32 shared programs, most of the improvement came from calibrating the sum. In Norman, adding the gap and product of the two singles changed mean error from **0.5403 to 0.5400**. The original ensemble’s repeatability penalty gave a small, uncertain improvement. | [Feature comparison](stats/input_terms/input_terms_modelMetrics.csv) · [Two-screen errors](stats/class_score/class_score_developmentMetrics.csv) |
| How does ridge compare on a published dataset? | On the five Ahlmann-Eltze Norman splits, mean scaled error across our 32 program scores was **0.353** for ridge, **0.359** for calibrated sum and **0.404** for addition. The lab’s SHERLOCK release supports a separate gene-level comparison. | [Program benchmark](stats/bench_score/bench_score_programRanking.csv) · [SHERLOCK marker coverage](stats/bench_sherl/bench_sherl_programCoverage.csv) |
| Can we flag unusual responses? | When ridge flagged the highest-ranked tenth, **32.7%** of flagged Norman responses and **59.4%** of flagged Wessels responses were unusually far from addition. About **11%** of measured responses qualified in each screen. Wessels had a larger share above addition, which limits comparisons between the two percentages. | [Precision, recall and prevalence](stats/event_score/event_score_metrics.csv) |
| Do predicted programs move together as they do in cells? | Across the original 27 pairs, the correlation between glycolytic and erythroid RNA was **−0.671** in the measurements and **−0.087** in the penalized ensemble forecasts. In a separate 32-program analysis, **0 of 29** Norman associations between departures from addition met the same replication rule in Wessels. | [Measured and forecast networks](paper/study_paper/study_paper_expandedNetwork.svg) · [29-link replication](stats/knock_check/knock_check_linkComparison.csv) |

A biological example helps read the sign of a departure. Knocking down **MED22** and **MED24** separately predicted a 1.283 log₂-unit decrease in ribosome-biogenesis RNA when combined. The observed decrease was 0.586. The double therefore buffered the fall in RNA. The marker measurements alone cannot establish what happened to ribosome production. [Guide-order measurements](stats/media_trace/media_trace_programViews.csv)

## Repository map

```mermaid
flowchart LR
    CPUP["CPUP"]
    CPUP --> reading["Read the study"]
    CPUP --> analysis["Follow the analysis"]
    CPUP --> reproduce["Reproduce a result"]
    CPUP --> legal["legal"]
    reading --> paper["paper"] & mkrp["mkrp"]
    analysis --> input["input"] & codes["codes"] & stats["stats"]
    reproduce --> books["books"] & tests["tests"] & ships["ships"]
```

| Directory guide | What to find there |
| --- | --- |
| [paper](paper/README.md) | Chunni and Mohammed’s revised report, the scientific appendix, and the earlier manuscript draft. The revised report is available in Markdown and PDF. |
| [mkrp](mkrp/README.md) | Scientific protocols, program definitions, model choices, validation rules and experiment-by-experiment interpretation. |
| [input](input/README.md) | [Retrieve the datasets](input/README.md#retrieve-the-datasets) for Norman and Wessels. This folder also contains marker lists and program definitions. |
| [codes](codes/README.md) | Python implementations for scoring RNA, fitting models, evaluating predictions and drawing the figures. |
| [stats](stats/README.md) | Frozen splits, measurements, fitted predictions, comparison tables, figures and computational verification records. |
| [books](books/README.md) | Run All notebooks for individual analyses. |
| [tests](tests/README.md) | Regression tests for data handling, model fitting and evaluation. |
| [ships](ships/README.md) | Installation and reproduction instructions, software requirements, the original-to-current path index and the command that prepares a runnable study directory. |
| [legal](legal/README.md) | Notices supplied with third-party software used by the project. |

## Reproduce an analysis

The released measurements are sufficient for the core CPU analyses. From the repository root, install the Python dependencies, prepare a separate study directory and run the test for predicting unusual responses. The prepared directory uses the file and module names recorded when the experiments were run, so published checksums and analysis commands can be used directly. [Environment and execution guide](ships/README.md)

```sh
python3.13 -m venv ../cpup-env
. ../cpup-env/bin/activate
python -m pip install -r ships/setup_tools/setup_tools_requirements.txt
python ships/local_tools/cpup_run_study.py ../cpup-study
cd ../cpup-study
PYTHONPATH=src python -m unittest discover -s tests -p 'test_program_event_forecasts.py'
```

For an interactive example, open the [original ensemble notebook](books/blend_model/blend_model_normanEnsembleV1.ipynb) or the [unusual-response notebook](books/event_score/event_score_programEventForecasts.ipynb) and select **Run All**. The [test guide](tests/README.md) gives the full suite command, and the [notebook guide](books/README.md) lists each experiment. Each top-level directory has a README. Subdirectories use a name such as `study_paper`, and ordinary files use names such as `study_paper_report.pdf`. The [path index](ships/paths_table/cpup_path_index.tsv) translates filenames in earlier computational records into their current locations.

## Authors and license

Mohammed Al-Tal and Chunni Ji contributed equally to this project for *Statistical Machine Learning for Genomics*, Fall 2026, Columbia University. The project software and accompanying documentation are available under the MIT License. Upstream datasets and third-party software retain their original terms. [MIT License](LICENSE) · [Third-party notices](legal/README.md)
