"""Published compressed files and byte lengths for the filtered Norman GEO release."""

GEO_BASE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl/"

GEO_FILES = {
    "features": ("GSE133344_filtered_genes.tsv.gz", 264_791),
    "barcodes": ("GSE133344_filtered_barcodes.tsv.gz", 429_928),
    "guides": ("GSE133344_filtered_cell_identities.csv.gz", 1_956_905),
    "matrix": ("GSE133344_filtered_matrix.mtx.gz", 1_130_430_845),
}

CONTROL_CONSTRUCTS = {
    "NegCtrl0_NegCtrl0",
    "NegCtrl10_NegCtrl0",
    "NegCtrl11_NegCtrl0",
}
