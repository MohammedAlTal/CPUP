# Reproducing the Norman v1 evaluation

For a review on a CPU, open the [standalone v1 notebook](../../books/blend_model/blend_model_normanEnsembleV1.ipynb) and select **Run all**. It uses the published development inputs and the archived test labels. The locked forecasts can be reconstructed from the saved parameters and the two parent scores for each pair. The raw count matrix is needed only to derive the original RNA measurements.

## Release order

1. The [dated amendment](../score_notes/score_notes_v1Amendment.md) records the eight methods and the six relationships before the team evaluated any test RNA. Use this canonical document to follow its links. The copy stored with the freeze preserves the exact bytes that were signed.
2. The [freeze](../../stats/model_fixed/model_fixed_manifest.json) records the content hashes of the inputs, code, models, forecasts, development results and the exact amendment. Fold 0 in the two parameter tables denotes the final fit on all 104 development pairs. Folds 1–5 are the nested development fits. [Ridge coefficients](../../stats/model_fixed/model_fixed_ridgeFits.csv) · [Blend weights and objective terms](../../stats/model_fixed/model_fixed_weights.csv) · [Locked forecasts](../../stats/model_fixed/model_fixed_lockedPredictions.csv)
3. The [opening record](../../stats/model_fixed/model_fixed_v1Unblinding.json) binds the test measurement to the freeze receipt. The measurement archive retains the marker effects, lane totals and four program scores against T controls. [RNA measurement manifest](../../stats/tests_shift/tests_shift_manifest.json)
4. The [test manifest](../../stats/model_tests/model_tests_manifest.json) binds the scored predictions and figures to both the model and measurement releases. A subsequent CLI invocation verifies and returns the archived release.

## Command line

From the project root with the numerical dependencies installed:

```sh
PYTHONPATH=src python3 -m cdse_panel.ensemble_v1_cli freeze
PYTHONPATH=src python3 -m cdse_panel.ensemble_v1_cli evaluate
PYTHONPATH=src python3 -m unittest discover -s tests
```

The first command reuses an existing verified freeze. On initial creation it fits all eight methods from development labels, parent single measurements and split assignments. The second command reuses a verified completed evaluation. For the original raw evaluation, it checked the saved forecasts, opened the held-out RNA once, saved the count summaries, and scored every model against the same labels. An exclusive filesystem lock serializes concurrent calls. A missing or modified artifact is grounds to restore the release from its saved hashes. [Freeze receipt](../../stats/model_fixed/model_fixed_v1Freeze.sha256) · [Project map](../README.md)

## Verification

- An independent ridge solver and bounded optimizer reproduced the ordinary and penalized weights across all six fitting scopes. Replaying the frozen ridge coefficients, scales and weights reproduced all eight forecasts for every development and test row. Changing the labels in any outer development fold left its eight forecasts and parameters identical. [Fold isolation test](../../tests/model_tests/model_tests_ensembleFoldIsolation.py)
- The test archive contains 224 lane rows, 567 marker shifts and 108 program scores. Independent arithmetic on those lane rows reproduced every program score to within 10⁻¹⁵ log₂ units. Independent calculations also recovered all eight test MAEs, the 13 paired comparisons and the 30 correlation entries (six relationships across five sources).
- In a clean directory with dependencies installed, the offline notebook reproduced 15 published CSVs and 10 PNG/SVG files byte for byte in 1.52 seconds. The replay test verifies that an existing evaluation returns from the archive and that altering a frozen forecast is caught before raw access. [Archive test](../../tests/model_tests/model_tests_v1FreezeReplay.py)
