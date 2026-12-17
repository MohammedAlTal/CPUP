# Which programs should enter the expanded atlas?

The first cohort comprises the 39 manual program names present in both the Norman K562 activation and Wessels THP-1 knockdown registries. Only 21 started with identical marker lists. A common name alone cannot guarantee a comparable measurement. The [review table and evidence](panel_plans_sharedProgramReview.md) document what survives the shared definition. Eligibility for measurement, reproducibility across samples, and a measurable perturbation response are different decisions.

## Three collections with different purposes

| Collection | First candidates | Biological question | Promotion rule |
|---|---|---|---|
| Shared manual programs | Cell cycle, glycolysis, respiratory complexes, RNA processing, translation and protein quality control | Can the same marker definition be measured in both screens? | Intersect same-direction markers, exclude direct targets from either screen, audit control detection and retain reason codes for all 39. |
| Lineage programs | K562 heme and erythroid maturation, THP-1 phagocyte and lysosomal functions | Does a perturbation shift lineage-associated transcripts? | Use cell-type evidence and review marker specificity independently of the shared filter. Report within each screen. |
| Alternative definitions | Curated Hallmark pathways, signed CollecTRI targets, control NMF and single-response modules | How sensitive is the conclusion to the way a program was defined? | Freeze source release, sign convention and training scope. Evaluate on comparable endpoints in the [family study](panel_plans_familyComparison.md). |

Keep the four originally frozen K562 endpoints as historical references, with their original markers and units. The shared intersection for a similarly named program is a separate version. A reviewer should be able to reconstruct every change from the two source lists and the retained markers.

## Biological review

1. Write one sentence for what a shift in each program measures. G2/M reflects mitotic transcripts and can move when the proportion of cycling cells changes. Respiratory-complex RNA measures abundance of transcripts and requires an independent functional assay to establish flux.
2. Inspect single-marker dominance, discordant marker direction and shared markers with neighboring programs. If one gene drives most of a shift, show the response after omitting it. A concentration of control reads in a marker does not by itself prove it dominates a mean of log changes.
3. Check terminology against species, cell line, assay and state. Use a separate label for a mixed process, a context-specific endpoint or an uncertain gene assignment. Preserve flagged candidates in the denominator.
4. For literature overlays, record the studied cell type, perturbation, readout and directional finding. Reserve a source distinct from the pathway resource used to build each set for external annotation. The two effects cited on CPUP slide 4 are related K562 observations. Keep their scope visible. [Existing K562 literature review](../panel_notes/panel_notes_networkLiterature.md)

## Selection of representative panels

Use a fixed subset of development data or inner folds to identify interpretable, repeatable variation across pairs. Select one example with reproducible signal, one in which overlap or a single marker explains a correlation, and one where the forecast misses a measured effect. Keep the full network and all eligible programs in the evaluation. Ranking examples for display and estimating their performance on the same data would overstate their representativeness.

[Planning index](../README.md) · [Reactome pathway releases](https://reactome.org/download/) · [Original panel decisions](../panel_notes/panel_notes_panelDecision.md)
