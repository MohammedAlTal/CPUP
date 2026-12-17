# Which Mediator knockdown responses hold across guide orders?

**MED22 + MED24 ribosome-biogenesis and spliceosome RNA cleared the original cutoffs in both guide orders under both reference assignments.** The ribosome-biogenesis response has the stronger margin and is less sensitive to individual markers. The other two responses each missed the magnitude threshold once. Across all four responses, every measurement retained the pooled direction relative to addition. [Four-event summary](../../stats/media_trace/media_trace_eventSummary.csv) · [Order-level cutoffs](../../stats/media_trace/media_trace_orderSummary.csv)

![Four Wessels program responses by guide order and reference half, with signed contributions from their leading markers](../../stats/media_trace/media_trace_figuresGuideOrderMarkers.png)

*In A, the column groups show which guide position MED24 occupies. Within each group, A and B designate the two sets of parent and control cells. Each number is the smallest direction-aligned cutoff ratio across two additive rules and two RNA readouts. The two tan cells fall below the passing cutoff of 1. In B, teal and orange mark the two orders. Each segment joins the two reference-half estimates for one marker in that physical order. The segments show sensitivity to the reference cells. The marker selection uses pooled log2 RNA.* [Vector figure](../../stats/media_trace/media_trace_figuresGuideOrderMarkers.svg) · [Run All notebook](../../books/media_pairs/media_pairs_wesselsMediatorMarkers.ipynb)

| Double knockdown | RNA program | Direction vs addition | Order/reference views passing | Weakest ratio | Leading pooled log2 contributions | Top three share of absolute contributions |
|---|---|---|---:|---:|---|---:|
| MED22 + MED24 | Ribosome biogenesis | Above | 4 / 4 | 1.276 | RRP12, NOC4L, IMP4 | 15.7% |
| MED22 + MED24 | Spliceosome | Above | 4 / 4 | 1.035 | PRPF19, SNRPF, PRPF4 | 29.2% |
| MED22 + MED24 | Lysosome | Below | 3 / 4 | 0.992 | TPP1, CTSD, CTSA | 23.7% |
| MED16 + MED24 | Ribosome biogenesis | Above | 3 / 4 | 0.264 | NOP16, WDR75, BOP1 | 14.6% |

## What changed biologically?

Under MED22 + MED24, pooled ribosome-biogenesis RNA **fell less than expected**. Its mean marker shift was −0.586 log2 units, compared with −1.283 expected by log addition. The spliceosome signal was also a smaller decrease than expected (−0.087 observed, −0.544 expected). For lysosome RNA, the marker panel **rose less than expected** (+0.555 observed, +1.336 expected). Under MED16 + MED24 the ribosome-biogenesis shift was −0.443 versus −0.931 expected. These are RNA abundances relative to lane-matched non-targeting controls in the Wessels assay. RNA alone does not establish rates of ribosome production, splicing or lysosomal activity. [All measured shifts and expectations](../../stats/media_trace/media_trace_programViews.csv)

**MED22 + MED24 ribosome biogenesis.** In pooled cells, 39 of 48 markers contributed in the above-addition direction. RRP12, NOC4L and IMP4 each remained positive in every guide-order/reference view. The MED22 single arm had only 2, 3 and 4 RNA molecules (UMIs) for these three markers, respectively, so the additive expectations for individual genes are sparsely measured. Changing the readout to linear CPM put NPM1 first. NPM1 was also the only single-marker omission that caused the program to miss an original cutoff.

**MED22 + MED24 spliceosome.** In pooled cells, 27 of 35 markers supported the above-addition response. PRPF19 was the largest contributor on the log readout. SNRPF also supported the response and was better measured in the MED22 single (68 UMIs, versus 3 for PRPF19). Twelve of the 35 possible one-marker omissions took the program below the joint cutoff. This makes its four-view pass more dependent on panel membership than the ribosome-biogenesis result.

**The two partial responses.** All 28 lysosomal markers contributed below expectation on the pooled log readout. With MED24 first, the weakest ratio was 0.992 with reference A and 1.380 with B. For MED16 + MED24, the same order produced a much wider range, from 0.264 to 1.178. That order had 50 double cells compared with 162 in the forward order. For MED22 + MED24 there were 120 double cells per order. Differences in cell support, guide identity and the reference estimates can all affect these comparisons. [Every ranked marker](../../stats/media_trace/media_trace_markerDrivers.csv) · [Raw marker counts, CPMs and expected values](../../stats/media_trace/media_trace_markerContributions.csv)

## How to read the evidence

- The four events had already passed in at least eight of ten cell allocations in Wessels. This is a selected-case technical follow-up in the same screen. Wessels measured two physical guide orders per double. Each order is evaluated twice using the same double cells and a different set of single-gene and control cells. The four views therefore contain two ordered double measurements. [Selection and scoring rules](extra_notes_mediatorMarkerDesign.md) · [Original Wessels replication](extra_notes_wesselsRankLinkResults.md)
- A marker’s contribution is its frozen weight times its observed-minus-expected shift. For a below-addition response the most negative contributions carry the signal. The top-three percentage divides their total absolute contribution by the sum of absolute contributions across every marker. The full table includes opposing markers. The leading markers differ between CPM and log2 because those readouts weight abundance differences differently. [Leaders by rule and readout](../../stats/media_trace/media_trace_readoutLeaders.csv)
- The omission calculation renormalizes the remaining weights and reuses the original panel’s scales and cutoffs. It measures sensitivity of the existing decision. A revised panel would need new calibration. Marker contributions quantify each transcript’s share of the measured score. Establishing a causal mediator would require additional evidence. [Single-marker omission results](../../stats/media_trace/media_trace_markerOmissions.csv)

The raw reconstruction matched all 80 program-level readouts from the previous Wessels analysis. A separate calculation verified the per-marker contributions. The CPU notebook rebuilds the rankings, recomputes every marker omission and draws both figures using archived measurements. Joung outcomes remained sealed.

The [comparison across all assayed Mediator pairs](extra_notes_mediatorPairResults.md) tests how often the ribosome-biogenesis result recurs with a different partner.
