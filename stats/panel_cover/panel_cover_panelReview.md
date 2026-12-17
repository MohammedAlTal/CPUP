# K562 marker panel review

**6 of 6 candidate programs meet the proposed minimum of four eligible markers.** The panel is provisional. Chunni and Mohammed can use the exclusions below to review the meaning of each remaining signature.

The S reference contains **2,425 control cells** and **37,451,405 transcriptome-wide UMIs**. Eligibility requires an exact, unique feature match, at least 1 pooled CPM, detection in at least 5% of S cells, and a marker outside the set of screen targets. Decisions use unrounded measurements.

| Dictionary ID | Program | Unique matches / listed | Pass both expression cutoffs¹ | Eligible / listed | Eligible genes | Excluded genes and reasons |
|---|---|---:|---:|---:|---|---|
| P2 | Cell Cycle & Proliferation | 9/9 | 7 | 7/9 | CDK4, CDK6, PCNA, MCM2, MCM7, E2F1, RB1 | CCND1 (CPM <1 and detection <5%), CDKN1A (screen target and CPM <1 and detection <5%) |
| P5 | JAK-STAT Cytokine | 9/9 | 7 | 6/9 | JAK1, STAT3, STAT1, SOCS1, SOCS3, IFNGR1 | JAK2 (detection <5%), IRF1 (screen target), IL2RG (detection <5%) |
| P6 | MHC-I Antigen Presentation | 11/11 | 8 | 8/11 | B2M, HLA-C, TAP2, TAPBP, CALR, CANX, PSME1, PSME2 | HLA-A (detection <5%), HLA-B (detection <5%), TAP1 (detection <5%) |
| P7 | Complement Evasion | 6/6 | 5 | 5/6 | CD47, CD55, CD59, CFH, CFD | CFHR1 (CPM <1 and detection <5%) |
| P9 | Hematopoietic TFs | 8/8 | 7 | 6/8 | GATA1, GATA2, TAL1, LMO2, NFE2, RUNX1 | KLF1 (screen target), FLI1 (CPM <1 and detection <5%) |
| P11 | Glycolysis | 9/9 | 9 | 9/9 | GAPDH, ENO1, ALDOA, LDHA, PKM, PGK1, TPI1, HK1, GPI | — |

¹ Counts every uniquely matched marker that passes CPM and detection, including direct targets. The eligible count also applies the screen-target exclusion. Program names and IDs follow the atlas’s `PROGRAMS_K562` dictionary.

## Marker measurements

Detection is the number of S cells with at least one UMI for that marker, divided by all S cells. Pooled CPM is one million times the marker's total UMIs in S divided by all transcriptome UMIs in the same cells. A dash denotes an unavailable measurement. Each exclusion lists every failed rule.

| ID | Marker | Marker UMIs | Detected S cells | Detection (%) | Pooled CPM | Proposed decision |
|---|---|---:|---:|---:|---:|---|
| P2 | CCND1 | 0 | 0/2,425 | 0.00 | 0.00 | Exclude (CPM <1 and detection <5%) |
| P2 | CDK4 | 10,406 | 2,304/2,425 | 95.01 | 277.85 | Eligible |
| P2 | CDK6 | 2,576 | 1,505/2,425 | 62.06 | 68.78 | Eligible |
| P2 | PCNA | 3,767 | 1,689/2,425 | 69.65 | 100.58 | Eligible |
| P2 | MCM2 | 1,241 | 926/2,425 | 38.19 | 33.14 | Eligible |
| P2 | MCM7 | 3,095 | 1,675/2,425 | 69.07 | 82.64 | Eligible |
| P2 | E2F1 | 982 | 762/2,425 | 31.42 | 26.22 | Eligible |
| P2 | RB1 | 861 | 708/2,425 | 29.20 | 22.99 | Eligible |
| P2 | CDKN1A | 31 | 19/2,425 | 0.78 | 0.83 | Exclude (screen target and CPM <1 and detection <5%) |
| P5 | JAK1 | 1,500 | 1,108/2,425 | 45.69 | 40.05 | Eligible |
| P5 | JAK2 | 92 | 91/2,425 | 3.75 | 2.46 | Exclude (detection <5%) |
| P5 | STAT3 | 2,026 | 1,294/2,425 | 53.36 | 54.10 | Eligible |
| P5 | STAT1 | 687 | 592/2,425 | 24.41 | 18.34 | Eligible |
| P5 | SOCS1 | 756 | 593/2,425 | 24.45 | 20.19 | Eligible |
| P5 | SOCS3 | 155 | 142/2,425 | 5.86 | 4.14 | Eligible |
| P5 | IRF1 | 145 | 142/2,425 | 5.86 | 3.87 | Exclude (screen target) |
| P5 | IL2RG | 122 | 111/2,425 | 4.58 | 3.26 | Exclude (detection <5%) |
| P5 | IFNGR1 | 239 | 223/2,425 | 9.20 | 6.38 | Eligible |
| P6 | B2M | 25,096 | 2,408/2,425 | 99.30 | 670.10 | Eligible |
| P6 | HLA-A | 98 | 95/2,425 | 3.92 | 2.62 | Exclude (detection <5%) |
| P6 | HLA-B | 125 | 119/2,425 | 4.91 | 3.34 | Exclude (detection <5%) |
| P6 | HLA-C | 844 | 678/2,425 | 27.96 | 22.54 | Eligible |
| P6 | TAP1 | 66 | 64/2,425 | 2.64 | 1.76 | Exclude (detection <5%) |
| P6 | TAP2 | 275 | 258/2,425 | 10.64 | 7.34 | Eligible |
| P6 | TAPBP | 914 | 740/2,425 | 30.52 | 24.40 | Eligible |
| P6 | CALR | 10,127 | 2,320/2,425 | 95.67 | 270.40 | Eligible |
| P6 | CANX | 6,607 | 2,192/2,425 | 90.39 | 176.42 | Eligible |
| P6 | PSME1 | 1,468 | 1,035/2,425 | 42.68 | 39.20 | Eligible |
| P6 | PSME2 | 2,970 | 1,502/2,425 | 61.94 | 79.30 | Eligible |
| P7 | CD47 | 2,850 | 1,569/2,425 | 64.70 | 76.10 | Eligible |
| P7 | CD55 | 790 | 658/2,425 | 27.13 | 21.09 | Eligible |
| P7 | CD59 | 1,890 | 1,243/2,425 | 51.26 | 50.47 | Eligible |
| P7 | CFH | 650 | 539/2,425 | 22.23 | 17.36 | Eligible |
| P7 | CFD | 4,221 | 1,902/2,425 | 78.43 | 112.71 | Eligible |
| P7 | CFHR1 | 0 | 0/2,425 | 0.00 | 0.00 | Exclude (CPM <1 and detection <5%) |
| P9 | GATA1 | 3,935 | 1,806/2,425 | 74.47 | 105.07 | Eligible |
| P9 | GATA2 | 1,442 | 991/2,425 | 40.87 | 38.50 | Eligible |
| P9 | TAL1 | 964 | 761/2,425 | 31.38 | 25.74 | Eligible |
| P9 | LMO2 | 3,944 | 1,712/2,425 | 70.60 | 105.31 | Eligible |
| P9 | KLF1 | 2,280 | 1,378/2,425 | 56.82 | 60.88 | Exclude (screen target) |
| P9 | NFE2 | 1,822 | 1,223/2,425 | 50.43 | 48.65 | Eligible |
| P9 | RUNX1 | 1,538 | 1,099/2,425 | 45.32 | 41.07 | Eligible |
| P9 | FLI1 | 0 | 0/2,425 | 0.00 | 0.00 | Exclude (CPM <1 and detection <5%) |
| P11 | GAPDH | 78,040 | 2,424/2,425 | 99.96 | 2083.77 | Eligible |
| P11 | ENO1 | 25,651 | 2,404/2,425 | 99.13 | 684.91 | Eligible |
| P11 | ALDOA | 22,853 | 2,405/2,425 | 99.18 | 610.20 | Eligible |
| P11 | LDHA | 10,723 | 2,229/2,425 | 91.92 | 286.32 | Eligible |
| P11 | PKM | 8,359 | 2,246/2,425 | 92.62 | 223.20 | Eligible |
| P11 | PGK1 | 6,146 | 2,092/2,425 | 86.27 | 164.11 | Eligible |
| P11 | TPI1 | 25,708 | 2,411/2,425 | 99.42 | 686.44 | Eligible |
| P11 | HK1 | 3,913 | 1,839/2,425 | 75.84 | 104.48 | Eligible |
| P11 | GPI | 2,395 | 1,490/2,425 | 61.44 | 63.95 | Eligible |

## Cohort and interpretation

The source is the original filtered K562 CRISPRa experiment (GSE133344). The analysis uses positive-library control singlets with good guide coverage from three non-targeting constructs (`NegCtrl0_NegCtrl0`, `NegCtrl10_NegCtrl0`, and `NegCtrl11_NegCtrl0`). The 7,275 accepted reference cells were assigned within lane and construct to S (2,425), D (2,425), or T (2,425). This marker audit uses S only. [GEO source files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/)

The measurements establish baseline transcript detectability. During review, consider whether the eligible markers still describe the named program and whether opposing marker directions could cancel in an average. Document any membership change before examining paired responses.

[Program summary CSV](panel_cover_programCoverage.csv) · [Marker measurements CSV](panel_cover_markerCoverage.csv)
