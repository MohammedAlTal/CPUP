# Release and reproduction

Installation helpers, reproduction settings and the path index for locating files from earlier versions of this repository.

[Repository guide](../README.md)

Run All works directly from the cloned repository. The 33 notebooks that need historical relative paths open a temporary working copy for the lifetime of the kernel. To retain output files, run `python ships/local_tools/cpup_run_study.py ../cpup-work` from the repository root and use notebooks or commands in the resulting persistent working copy. The [dataset notes](../mkdwn/assay_notes/README.md) describe any external inputs to supply locally.

## Contents

| Folder | What you can find here |
| --- | --- |
| [Environment requirements](setup_tools/README.md) | Dependency specifications for reproducing the analysis. |
| [Execution and installation tools](local_tools/README.md) | Run the scientific commands from a checkout, resolve module imports or build the installable package. |
| [Path and module indexes](paths_table/README.md) | Translate historical filenames and import names to the current project layout. |
