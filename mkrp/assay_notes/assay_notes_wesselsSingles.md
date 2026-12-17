# Can the THP-1 programs be measured repeatedly?

Every supplied Wessels manual and Hallmark panel retained at least four markers. Their ability to rank the same knockdowns in two cell samples varied widely. The table summarizes the median Spearman correlation across ten splits for each program, then the median and range of those values within each family. [Family summary](../../stats/knock_genes/knock_genes_summary.csv) · [All 96 programs](../../stats/knock_genes/knock_genes_panelQc.csv)

| Family | Scored | Lists that lost markers | Median ρ across 26 singles | Range across programs | Median ρ across 24 pair parents |
| --- | ---: | ---: | ---: | ---: | ---: |
| Manual | 46/46 | 5 | 0.413 | −0.035 to 0.882 | 0.421 |
| Hallmark | 50/50 | 37 | 0.559 | −0.007 to 0.739 | 0.556 |

The 15-gene myeloid phagocyte signature had median ρ **0.784** across the 26 singles and **0.736** among pair parents. G1/S replication reached **0.563** and **0.561**. The nine-gene glycolytic enzyme list reached **0.332**, compared with **0.739** for the broader 123-gene Hallmark glycolysis set. Those sets differ in size and biological scope. Higher repeatability by itself cannot establish greater biological specificity or better double prediction.

## Does the RNA denominator affect the ranking check?

The supplied count matrix contains technical features and its total differs from the published RNA library size. We repeated the calculation using the published per-cell RNA totals in place of the sum over the 20,631 putative endogenous features. Marker eligibility, cells, lanes and splits stayed fixed. Across 96 sets the median absolute change in repeatability was zero. The largest change was **0.0065** for translation initiation and elongation. The two choices agree closely for this ranking diagnostic. The precise feature provenance and the effect on double forecasts still require review. [Count audit](assay_notes_cohortPreflight.md) · [Both estimates per program](../../stats/knock_genes/knock_genes_panelQc.csv)

## Which targets and controls contributed?

The 28 measured single-gene conditions include 26 targets seen in pairs plus two single-only labels, ATXN7L3 and CD14. Applying the 30-cell support rule removes MYB and MED13L, leaving a different group of 26 conditions and 2,146 cells. We report a second calculation on the 24 remaining pair parents using the very same cell splits. The single-only conditions stay separate from the non-targeting control pool. [Single-condition support](../../stats/knock_genes/knock_genes_singleSupport.csv) · [Screen design and evidence](assay_notes_screenEvidence.md)

The assignment check cross-references the source labels, perturbation count and array annotation. Within lane and control construct, shuffle barcode-sorted control cells with seed 4480 and cycle through S, D and T. The 424 controls partition into **142 S**, **141 D** and **141 T** cells. Only S enters screening and scoring, with 17, 40, 34 and 51 controls in lanes L1 through L4. The smallest lane has just eight or nine controls per half. [Assignments by zero-based source row](../../stats/knock_genes/knock_genes_controlRoles.csv)

## How the pilot works

1. Use the supplied manual and Hallmark memberships, omitting the registry's outcome-based validation columns. These are already filtered gene lists. Rescreening them cannot restore genes discarded upstream or establish independent endpoint discovery.
2. Read expression for supported singles and S controls. Recompute library sizes from the first 20,631 RNA columns. The trailing 421 features include engineered transcripts and array identifiers. Keep unique non-target RNA symbols, excluding all 28 target names and the DCAF1 alias of VPRBP. At least 5% detection and 1 pooled CPM in S retain 2,946 of the 3,006 candidate symbols. Require at least four surviving genes per list.
3. Score each condition with the project's lane-matched log₂ CPM ratio, 0.05 CPM pseudocount and equal marker weights. Recompute the shifts in two disjoint target and reference halves for each seed from 4500 to 4509. One lane-specific reference is shared across conditions within each half. The splits reuse the same screen. They assess sampling variation within that screen. [Scoring](../panel_notes/panel_notes_responseScoring.md) · [Repeatability](../panel_notes/panel_notes_measurementRepeatability.md)

For review, Chunni can check the THP-1 rationale and gene provenance for the phagocyte and G1/S lists, and whether the two glycolysis definitions answer the same biological question. Before forecasting, specify endpoints independently of the double measurements, assess technical replicate agreement and define the Wessels split. The pilot selects no forecasting endpoints.

Run `PYTHONPATH=src python -m cdse_panel.wessels_single_cli` with NumPy, pandas, SciPy and h5py and the supplied local source files. An independent calculation checked the control assignments and all 96 retained marker counts. It reproduced both target-set summaries for the four examples above from the selected count rows. [Run receipt](../../stats/knock_genes/knock_genes_manifest.json) · [Draft map](../README.md)
