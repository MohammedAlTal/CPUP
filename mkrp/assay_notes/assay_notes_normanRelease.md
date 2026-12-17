# Norman K562 data and release provenance

The original four-program analysis used the filtered count matrix from Norman et al.’s K562 CRISPR activation screen. Cells received non-targeting guides, a single activation, or a pair of activations. One pooled experiment was distributed across eight sequencing channels (`gemgroup`). Those channels allow technical comparisons and control matching. Biological replication across cultures remains an open question for any follow-up. [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6746554/) · [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344)

## Download and verify one release

To reproduce the original marker-coverage audit, run `PYTHONPATH=src python -m cdse_panel` from the [prepared study directory](../../README.md#reproduce-an-analysis). The downloader retrieves four compressed GEO files and the audit checks marker coverage. Its cache is `~/Library/Caches/cdse/GSE133344/` on macOS and `~/.cache/cdse/GSE133344/` on Linux. Use `--data-dir PATH` to choose a different location. [Norman downloader](../../codes/assay_count/assay_count_downloadNormanFiles.py)

All four objects below belong to GSE133344. The initial availability check read the annotation files and verified the matrix header by a byte-range request. The completed audit later streamed the full matrix. The review-input manifest records SHA-256 digests for all four downloads and identifies the expression measurements used for the signed-off endpoints. [Baseline audit manifest](../../stats/panel_cover/panel_cover_auditManifest.json) · [Review-input manifest](../../input/panel_k562s/panel_k562s_manifest.json)

| GEO file | Use |
|---|---|
| [Filtered matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/GSE133344_filtered_matrix.mtx.gz) | Integer UMI counts. The gzip object is 1,130,430,845 bytes. Its header declares 33,694 genes × 111,668 barcodes and 362,199,631 stored entries. |
| [Gene rows](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/GSE133344_filtered_genes.tsv.gz) | Two columns, Ensembl ID and supplied gene symbol, in matrix row order. |
| [Barcode columns](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/GSE133344_filtered_barcodes.tsv.gz) | 111,668 unique barcodes in matrix column order. Preserve the channel suffix. |
| [Guide assignments](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/GSE133344_filtered_cell_identities.csv.gz) | 111,445 distinct assigned barcodes. All matched the barcode file exactly. Exclude the 223 matrix-only barcodes from labeled analyses. |

The atlas reports 9,629 genes after its own filtering. Start with all 33,694 supplied rows so library sizes use the full measured transcriptome. Published benchmarks have used a subset with 100 single targets and 124 pairs. Recompute eligibility from this release. The original authors also describe their own barcode selection from raw counts, so this course cohort has its own documented selection. [Program atlas](../../input/atlas_panel/atlas_panel_dictionary.json) · [Benchmark](https://www.nature.com/articles/s41592-025-02772-6) · [Authors’ preprocessing](https://github.com/thomasmaxwellnorman/Perturbseq_GI/blob/master/GI_generate_populations.ipynb)

## Read the matrix within a CPU memory budget

Download compressed files to local runtime storage. Record sizes and SHA-256 digests. Read the Matrix Market header, then stream the compressed integer triples in bounded chunks using a compiled parser. Convert one-based indices to zero-based once. Sum counts across **all gene rows** into 64-bit per-cell library totals. Accumulate a separate small cell-by-marker matrix for the fixed panel, retaining Ensembl IDs to resolve ambiguous symbols. Validate the number of consumed entries against the header and reconcile library totals with the streamed sum. This avoids materializing the full dense matrix. Marker detection and pseudobulk counts can then be computed from the compact outputs. [Panel and scores](../panel_notes/panel_notes_responseScoring.md) · [Compute and tests](../usage_notes/usage_notes_analysisWorkflow.md)

If GEO transfer repeatedly fails, scPerturb offers a versioned, 698,680,199-byte H5AD (MD5 `c870e6967d91c017d9da827bab183cd6`). Before substituting it, verify integer counts, gene identifiers, and matched barcodes and constructs against the GEO manifests. Record any difference and regenerate eligibility and splits. [scPerturb release file](https://zenodo.org/records/13350497/files/NormanWeissman2019_filtered.h5ad?download=1)

[Draft map](../README.md) · [Guide assignments and reference controls](assay_notes_interventionsAndControls.md) · [Running the panel audit](../usage_notes/usage_notes_auditEntryPoints.md)
