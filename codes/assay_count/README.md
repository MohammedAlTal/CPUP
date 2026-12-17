# Norman data and counts

Retrieve the published Norman files and inventory the eligible activations.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Analysis notebooks](../../books/assay_count/README.md)

## Python modules

| File | Description |
| --- | --- |
| [assay_count_downloadNormanFiles.py](assay_count_downloadNormanFiles.py) | Download the four original filtered GSE133344 inputs. |
| [assay_count_normanPairInventory.py](assay_count_normanPairInventory.py) | Count support for each observed pair and its two single activations, then apply the 30-cell rule. |
| [assay_count_normanRelease.py](assay_count_normanRelease.py) | Published compressed files and byte lengths for the filtered Norman GEO release. |
| [assay_count_readNormanMetadata.py](assay_count_readNormanMetadata.py) | Read matrix axes and resolve the corresponding guide calls. |
| [assay_count_summarizeNormanCounts.py](assay_count_summarizeNormanCounts.py) | Reduce the compressed count matrix to per-cell libraries and candidate marker counts. |
