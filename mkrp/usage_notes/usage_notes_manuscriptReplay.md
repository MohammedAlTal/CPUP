# Reproduce the five figures registered for the earlier manuscript

The replay covers the five comparisons registered for the earlier manuscript draft. The original course report presented three figures, including a comparison of measured and predicted relationships among four Norman programs in Figure 3. The current manuscript expands that comparison to ten programs and adds the benchmark results in Figure 4. [Earlier draft](../../paper/first_draft/paper_manuscript_draft.md) · [Original course report transcription](../../paper/study_paper/study_paper_transcription.md) · [Current PDF](../../paper/study_paper/study_paper_report.pdf)

The historical replay at commit `a14763a022477eeaf27eed375eb9c9a6a6cb722c` matched all five main PNG files byte for byte. It verified 76 data and reference file hashes and recorded 88 loaded source modules. All forecast, technical-repeat, marker attribution and benchmark checks listed below passed. [Execution receipt](../../stats/study_check/study_check_receipt.json)

From the root of the current CPUP checkout, use Python 3.13 and the pinned scientific dependencies. The workspace tool creates `../cpup-study` with the input paths expected by the analyses. Choose a fresh directory for this step. If you already created that working directory using the repository README, activate its environment and start at `cd ../cpup-study`. The CPU replay writes a verification receipt beside the working directory.

```sh
python3.13 -m venv ../cpup-env
. ../cpup-env/bin/activate
python -m pip install -r ships/setup_tools/setup_tools_requirements.txt
python ships/local_tools/cpup_run_study.py ../cpup-study
cd ../cpup-study
PYTHONPATH=src python -m cpup.manuscript_replay.replay_manuscript \
  --root . --course-submission --receipt ../cpup-replay.json
```

| Earlier draft figure | Starting point | Reproduction check |
|---|---|---|
| 1. Historical forecasts | Per-pair errors and summary tables from the original 27-pair release | Verify the release checksums, aggregate all eight mean errors, recompute paired bootstrap comparisons and redraw. The original outcome release is preserved. |
| 2. Selection of 70 genes | Archived single RNA, development-pair measurements, whole-target assignments and frozen Norman center memberships | Refit the two selectors’ forecast models for all 499 partitions in both screens. Independently reconstruct selected genes and sampled held-target errors. Match the Norman and Wessels tables and the two-screen figure. |
| 3. Program departures | Single RNA and 104 Norman or 136 Wessels development-pair measurements | Refit each predictor with the frozen five pair folds and reconstruct training-only event cutoffs, predictions, summary metrics, paired comparisons and the precision–recall figure. Recompute the technical-repeat tables from archived cell-half measurements. |
| 4. Conditional forecasts after measuring 13 genes | Disjoint-cell measurements, archived forecasts, pair assignments and cell partitions | Independently refit the two primary cross-panel models from their measured inputs. Check the provenance of the prediction halves and recompute the paired summaries, sensitivity metrics and figure using the stored forecasts. |
| 5. Guide-order evidence | Marker-level measurements and program cutoffs for four selected Wessels responses | Recompute marker rankings and omissions, verify their arithmetic, and regenerate the figure. The two guide orders provide two measurements of each double. |

The supplementary checks recompute Ahlmann-Eltze profile ranks from the released per-pair model scores across the five splits, gene-retrieval summaries from split scores and the SHERLOCK reference from its five reported manuscript correlations. The local SHERLOCK comparison entries come from their archived score table.

The replay compares all tabular fields at their export precision and checks the complete pixel arrays of the five PNGs against their archived references. The current receipt identifies the verified workspace manifest, SHA-256 digests for loaded project modules and input files, package versions, rendering environment, numerical checks and figure digests. The historical receipt identifies the Git commit used for that run. The screen measurement archives are the entry point for this run. The separate experiment notebooks document construction of those measurements. [Earlier manuscript](../../paper/first_draft/paper_manuscript_draft.md) · [Methods](../../paper/suppl_notes/suppl_notes_methods.md)
