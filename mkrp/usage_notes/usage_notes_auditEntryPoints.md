# Running the panel audit

From the project root, the source-tree CLI runs the complete marker coverage audit.

```sh
PYTHONPATH=src python3 -m cdse_panel
```

For regular use, install the project into the active Python environment and invoke its named command.

```sh
python3 -m pip install -e .
cpup-panel-coverage
```

Use `cpup-panel-coverage --help` or `PYTHONPATH=src python3 -m cdse_panel --help` to list options. The macOS default for compressed GEO inputs is `~/Library/Caches/cdse/GSE133344`. Use `--data-dir` to change the input cache, `--output-dir` to select the review directory, or `--chunk-size` to limit triplets read per chunk. For a manual Colab CPU run, open the standalone notebook and choose **Run all**. [Panel coverage notebook](../../books/panel_specs/panel_specs_normanPanelCoverage.ipynb)

The local matrix download took 51.7 seconds. With the compressed inputs cached, the full CLI invocation took 22.11 seconds of wall time and the measured process peak was 549.36 MiB. These are measurements from the project machine. The run manifest also records the narrower interval through count validation and checksumming. [Audit manifest](../../stats/panel_cover/panel_cover_auditManifest.json)

An independent streaming read reproduced every marker count, detection fraction, eligibility decision and control assignment. A local Jupyter Run all from an empty directory also reproduced the CLI report and both coverage CSVs byte for byte using the cached GEO files. The portable notebook includes the six dictionary entries for use outside the project. Colab is available as a handoff option and was not needed for the measured run.

[Draft map](../README.md) · [Norman K562 data and release provenance](../assay_notes/assay_notes_normanRelease.md) · [Original candidate panels and marker coverage](../panel_notes/panel_notes_sourceAndCoverage.md)
