# Execution and installation tools

Run the scientific commands from a checkout, resolve module imports or build the installable package.

[Release and reproduction](../README.md) · [Repository guide](../../README.md)

From the repository root, run `python -m pip install .` inside an active Python environment to install the `cpup` package and its commands. Use `cpup-development-ridge --help` for the Norman ridge options.

## Python modules

| File | Description |
| --- | --- |
| [cpup_build_wheel.py](cpup_build_wheel.py) | Build the installable Python distribution from the canonical sources. |
| [cpup_import_path.py](cpup_import_path.py) | Expose the frozen Python modules under the public `cpup` import name. |
| [cpup_open_study.py](cpup_open_study.py) | Open a temporary working copy and keep it available for the notebook kernel while resolving historical analysis paths. |
| [cpup_run_study.py](cpup_run_study.py) | Materialize a new working directory with the file paths expected by the scientific modules, notebooks and tests. Available after installation as `cpup-study`. |
