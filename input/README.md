# Study inputs

Frozen marker definitions, source material and reference inputs used by the analyses. The release documentation identifies external data files and their sources.

[Repository guide](../README.md)

The [32-program marker table](../stats/panel_fixed/panel_fixed_markers.csv) records the shared markers used for scoring. The [review decisions](panel_fixed/README.md) explain changes to the definitions. The four-program K562 study has its own [review inputs](panel_k562s/README.md).

## Retrieve the datasets

First [prepare the study directory](../README.md#reproduce-an-analysis) and run the following from inside `cpup-study/`.

- **Norman · K562 activation (GSE133344).** Run `PYTHONPATH=src python -m cdse_panel` to download the four compressed GEO files and check marker coverage. The files go in `~/Library/Caches/cdse/GSE133344/` on macOS or `~/.cache/cdse/GSE133344/` on Linux. To choose another directory, pass `--data-dir PATH`. [Norman downloader](../codes/assay_count/assay_count_downloadNormanFiles.py)
- **Wessels · THP-1 knockdown (GSE213957).** Create `data/h5ad/` inside the study directory and save the file there as `data/h5ad/WesselsSatija2023.h5ad`. [Download the Wessels H5AD](https://zenodo.org/records/13350497/files/WesselsSatija2023.h5ad?download=1)

The expanded Norman analyses also read `data/h5ad/norman_2019_raw.h5ad`. Its source and the checksums for both screens are in the [dataset guide](../mkrp/assay_notes/assay_notes_publicSources.md#main-analyses).

## Contents

| Folder | What you can find here |
| --- | --- |
| [Frozen marker definitions](panel_fixed/README.md) | Reviewed manual program definitions, marker aliases and evidence for cross-screen scoring. |
| [Gene-retrieval reference](event_ranks/README.md) | Reference audit and metrics for Norman gene-level retrieval. |
| [K562 program inputs](panel_k562s/README.md) | Frozen review inputs for the original K562 program measurements. |
| [Manual program interpretations](panel_specs/README.md) | Biological descriptions of the shared manual programs. |
| [Measurement-error inputs](noise_input/README.md) | Norman and Wessels input arrays for the network measurement-error analysis. |
| [Original program panel material](atlas_panel/README.md) | Machine-readable copy of the original program panel material. |
| [Residual-network inputs](resid_links/README.md) | Program definitions and input arrays for estimating associations after subtraction of the additive baseline. |
| [THP-1 program inputs](panel_thp1s/README.md) | Frozen inputs for reviewing knockdown data in THP-1 cells. |
