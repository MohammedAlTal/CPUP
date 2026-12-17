# Dataset for measuring single-activation responses

**k562-review-v1** supplies the marker and library counts used for the signed-off single-activation measurements. It contains 49,694 cells from the filtered Norman GEO release. Of these, 47,269 carry a single gene activation and 2,425 belong to the previously assigned S reference controls. All 105 single targets occur in all eight technical lanes. Single-target sample sizes range from 95 to 1,629 cells, with a median of 406. [Norman GEO release](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344) · [Version manifest](../../input/panel_k562s/panel_k562s_manifest.json)

## Files

| File | Contents |
|---|---|
| [panels.json](../../input/panel_k562s/panel_k562s_panels.json) | Proposed primary, exploratory and individual-marker roles, original candidates, narrower membership, two sensitivity sets and source references. |
| [marker-decisions.csv](../../input/panel_k562s/panel_k562s_markerDecisions.csv) | One row per candidate with its source panel, eligibility, assigned role and reason. A gene omitted from the primary set for specificity can still appear in a stated sensitivity set. |
| [s-control-evidence.csv](../../input/panel_k562s/panel_k562s_sControlEvidence.csv) | Pooled marker UMIs, detected cells, CPM, target exclusions and the lane range and number of lanes meeting both expression thresholds. |
| [single-and-control-counts.csv.gz](../../input/panel_k562s/panel_k562s_singleAndControlCounts.csv.gz) | One row per retained barcode, seven metadata fields and integer raw counts for all 57 candidates. The compressed file is 2.37 MB. |
| [manifest.json](../../input/panel_k562s/panel_k562s_manifest.json) | Original release URLs and SHA-256 hashes, extraction dimensions, reference rules and hashes for the four other package files. |

The count table retains all 52 original markers and the five new erythroid candidates. Of these 57, 45 pass baseline eligibility. The signed-off roles assign 21 to primary scores, six to one exploratory score and 11 to individual-gene reporting. Seven more pass eligibility and appear only in the two broader sensitivity definitions. The other 12 have recorded exclusion reasons. [Biological review](../panel_notes/panel_notes_biologicalReview.md)

## Reading the count table

| Column | Meaning |
|---|---|
| `barcode` | Unique cell identifier matching the published matrix. |
| `gemgroup` | Technical lane used to match reference and treated cells. |
| `construct`, `guide_identity` | Two-slot guide construct and the full guide call from GEO. |
| `single_target` | Activated gene for a single-target cell. Blank for an S control. |
| `condition_role` | Either `single` or `S_control`. |
| `library_umis` | Total counts across all 33,694 original features. Use this denominator for CPM. |
| Gene-symbol columns | Raw marker UMIs. A zero means no count was observed for that gene in that cell. |

The counts support lane-matched pseudobulk scores and within-condition cell splits. Only singles and S controls enter this file. Development doubles, test doubles and their reference pools remain in the full release. A rank-based score over a gene-expression background or a cell embedding requires the full expression matrix. [Group definitions](assay_notes_interventionsAndControls.md) · [Pseudobulk score](../panel_notes/panel_notes_responseScoring.md) · [Single-response results](../panel_notes/panel_notes_singleResponseResults.md)

## Reproducing the files

From the project root, run the preparation CLI. It uses the original GEO download cache when available and writes the reviewed version under `data/program-panels/`.

```sh
PYTHONPATH=src python3 -m cdse_panel.prepare_review_cli
```

For a separate output directory, add `--output-dir PATH`. A project installed with `python3 -m pip install -e .` exposes the same command as `cpup-prepare-review`. The standalone notebook embeds the reviewed definition and the source functions, downloads missing GEO files, and writes to `k562-review-inputs/` in the working directory by default. Select **Run all** to rebuild it. [Preparation notebook](../../books/study_tools/study_tools_prepareK562ReviewInputs.ipynb)

An independent pass through the original sparse matrix matched all 2,832,558 exported marker counts and all 49,694 library totals. A separate reconstruction matched all 7,275 S/D/T control assignments. The 52 earlier eligibility decisions also matched. In a clean local Jupyter kernel with cached downloads, Run all took 24.2 seconds and reproduced every package file byte for byte. The timing is for the local machine. [Version manifest](../../input/panel_k562s/panel_k562s_manifest.json) · [Original marker audit](../../stats/panel_cover/panel_cover_panelReview.md) · [Draft map](../README.md)
