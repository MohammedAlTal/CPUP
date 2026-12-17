# Local and Colab compute budgets

The core benchmark can run on a CPU. Reading the count matrix is the largest job. Once counts have been reduced to cells × candidate markers, the statistical fit uses roughly a hundred pair rows and three predictor columns per program. Keep the compact count summaries so a change to the model does not trigger a second 1.13 GB transfer.

## Resources and compute limits

| Resource | Verified in planning | Implementation decision |
|---|---|---|
| Project machine | Apple Silicon, 10 logical CPUs, 24 GiB RAM. Python 3.13.9 imported NumPy 2.3.5, pandas 2.3.3, SciPy 1.16.3 and scikit-learn 1.8.0. The local data volume reported 664 GiB available at inspection. | Start here. Use a local scratch directory outside the Google Drive sync tree for the compressed inputs. Check free space again at run time. |
| Core dependencies | HTTPS access, gzip tools and the numerical stack above responded. The initial audit verified the dependencies. Record measured resource usage for each completed analysis. | The four GEO objects supply the counts and annotations for this analysis. Use CSV/NPZ for the compact artifacts. Matplotlib 3.10.9 is installed. This interpreter lacks JupyterLab and ipykernel. At implementation, use a project environment with a Jupyter kernel or open the same notebook in Colab. The core computation uses the numerical stack directly. |
| Standard CPU Colab | Design the audit for the user's 12 GB RAM runtime. Google documents variable hosted allocations. | Use a single **Run all** notebook, print the actual Python and package versions, disk and memory at start, and process the count matrix in bounded chunks. Save small completed outputs to Drive. [Colab FAQ](https://research.google.com/colaboratory/faq.html) |
| Frozen scGPT | The project Mac has a 10-core Apple M5 GPU with Metal support. An isolated environment runs float32 PyTorch. The encoder check on 64 Norman cells took 2.53 seconds locally. | The Run All notebook selects MPS or CUDA after a hardware check. It caches the count slice, weights and completed chunks. Hosted Colab is optional for reproduction. [Inference procedure](../embed_notes/embed_notes_scgptInference.md) |

For local reruns or the pair analysis, stop if the projected duration exceeds 30 minutes or the run reaches that limit. Hand off the single-run notebook for standard CPU Colab with 12 GB RAM, using runtime-local scratch for large files and Drive for durable summaries. The versioned single-activation and S-control counts supplied the completed single-response measurements. Future pair model fitting also requires double-activation counts and the disjoint D/T controls. A smaller harmonized H5AD is an alternate release with its own QC and potentially different gene denominator. Record a cohort change and regenerate the manifest, panel check and split if using it. [Data sources and fallback](../assay_notes/assay_notes_normanRelease.md) · [Results and figures](../panel_notes/panel_notes_singleResponseResults.md)

[Draft map](../README.md) · [Running the panel audit](usage_notes_auditEntryPoints.md) · [Implementation plan for the analysis notebook](usage_notes_analysisWorkflow.md)
