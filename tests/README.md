# Verification

Regression tests cover numerical calculations, data partitions and model evaluation. The quick check in the repository guide exercises the unusual-response classifier.

[Repository guide](../README.md)

Create the working copy from the repository root with `python ships/local_tools/cpup_run_study.py ../cpup-work`. Install the dependencies from the [repository guide](../README.md), then run the full suite from the prepared directory.

```sh
cd ../cpup-work
python -m pip install 'h5py>=3.10,<4'
PYTHONPATH=src python -m unittest discover -s tests
```

The HDF5 import in the guide-order and shared-score tests requires `h5py`. The two optional scGPT checks require PyTorch. Install the `scgpt` extra with `python -m pip install ".[scgpt]"` from the working copy. The [parity test](model_tests/model_tests_scgptReference.py) gives the cache setting for checking the upstream encoder.

## Contents

| Folder | What you can find here |
| --- | --- |
| [Model and data-isolation tests](model_tests/README.md) | Check numerical behavior, guards against data leakage and analysis outputs. |
| [Test fixtures](tests_input/README.md) | Small reference inputs used to check implementations. |
