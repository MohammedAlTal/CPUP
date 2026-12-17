# Original candidate panels and marker coverage

The original baseline audit used the K562 **Python dictionary** in the partner's atlas as its source of membership. The cards use a second numbering scheme. For example, P2 denotes cell cycle in the dictionary and JAK–STAT in the cards. The versioned JSON supplies stable analysis keys and preserves the original dictionary IDs. Mohammed signed off on the reviewed membership before scoring single activations. [Panel decision](panel_notes_panelDecision.md) · [Converted atlas](../../input/atlas_panel/atlas_panel_dictionary.json)

The source counts below precede expression filtering. The completed audit found 41 eligible markers among 52 candidates in 2,425 S controls. Use the audit for detection and pooled CPM, and the biological review for proposed endpoint roles and marker changes. [Original panel coverage](../../stats/panel_cover/panel_cover_panelReview.md) · [Biological review](panel_notes_biologicalReview.md) · [Proposed marker decisions](../../input/panel_k562s/panel_k562s_markerDecisions.csv)

## Six original candidates

| Program in the dictionary | ID | Listed | Available after excluding screen targets¹ | Interpretation to check |
|---|---|---:|---:|---|
| Cell cycle and proliferation | P2 | 9 | 8 | A shift can reflect a different proportion of cycling cells. CDKN1A is directly targeted. |
| JAK–STAT cytokine signaling | P5 | 9 | 8 | The panel mixes signal transducers and feedback genes. IRF1 is directly targeted. |
| MHC-I antigen presentation | P6 | 11 | 11 | RNA abundance measures this signature. Surface presentation would need a protein or functional readout. |
| Complement evasion | P7 | 6 | 6 | CFHR1 had zero UMIs in the S reference. Five other markers qualify. |
| Hematopoietic transcription factors | P9 | 8 | 7 | Lineage regulators can move in opposite directions. Inspect individual markers before interpreting a near-zero mean. KLF1 is directly targeted. |
| Glycolysis | P11 | 9 | 9 | A transcriptional response is measurable here. Metabolic flux is a different quantity. |

¹ Verified exact, unique gene-symbol matches in the original feature list after excluding genes targeted anywhere in the screen. The six candidate lists have no markers in common. Feature presence alone says nothing about how often a transcript is detected. [GEO feature and guide tables](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/)

**Eligibility for panel review.** The original coverage audit applied the atlas's baseline detectability thresholds using only the singles' reference controls. Each retained marker needs at least 1 pseudobulk count per million (CPM) and detection in at least 5% of those cells. Flag a program as meeting the proposed coverage rule when at least four markers are eligible. The marker table reports numerators, denominators and exclusions for biological review. These course thresholds emphasize baseline-detectable programs and can miss responses driven by initially silent genes. All six historical candidates cleared the four-marker minimum. Equal positive weights were the original proposal. The signed-off version averages the four primary sets and, separately, the exploratory cytokine set. It reserves the two descriptive sets for individual-marker reporting and fixes marker membership across conditions.

## What motivated the biological review

- **MHC-I.** HLA-B produced 125 UMIs and was detected in 119 of 2,425 S cells (4.91%). This threshold requires 122 positive cells. HLA-A and TAP1 also fall below 5%. HLA-C is the remaining eligible heavy chain. The signed-off panel uses four of the eight eligible markers for a narrower assembly and loading endpoint and retains the broader eight for sensitivity analysis.
- **Hematopoietic transcription factors.** KLF1 was detected in 1,378 of 2,425 cells (56.82%). Its exclusion follows the rule for direct CRISPRa targets. The signed-off panel reports the six eligible regulators individually. Glycolysis retains all nine proposed markers and offers a useful point of comparison for marker coverage. [Full marker measurements](../../stats/panel_cover/panel_cover_markerCoverage.csv)

[Draft map](../README.md) · [Biological review and recommended markers](panel_notes_biologicalReview.md) · [New erythroid panel](panel_notes_erythroidOutput.md) · [Lane-matched program response scores](panel_notes_responseScoring.md)
