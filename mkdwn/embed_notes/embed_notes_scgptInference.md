# Reproducing the frozen scGPT comparison

Open the [Run All notebook](../../books/embed_scgpt/embed_scgpt_normanScgpt.ipynb) on an Apple Silicon Mac with MPS or in Colab with a GPU runtime. It carries the frozen cell identities, gene list, RNA/PCA reference tables and analysis code. On a fresh runtime it fetches the public Norman counts and the pinned scGPT weights. The largest downloads are the 1.13 GB compressed GEO matrix and the 205 MB checkpoint. We tested the notebook on Apple MPS. The hosted Colab CUDA path is available for reproduction and has yet to be exercised. The notebook displays the comparison and produces `cpup-scgpt-results.zip` for review. [GEO release](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344) · [Pinned checkpoint](https://huggingface.co/wanglab/scGPT-human/tree/a24c237737a40f3720f75abb555489e9fe753be6)

From the repository root, install the optional dependencies and choose the device for inference. The readout fits run on the CPU.

```sh
python -m pip install -e '.[scgpt]'
cpup-scgpt --device mps
```

Use `--device cuda` on an NVIDIA GPU. The CLI places outputs in `results/scgpt`. It checks the reference tables and the contents of the sparse count matrix against SHA-256 digests. A fresh run reconstructs the slice from GEO and checks every selected cell’s whole-library UMI total. Completed inference chunks can be reused from the working cache when the inputs, encoder implementation, PyTorch version, device type, seed and batch size match. [Input verification](../../codes/embed_scgpt/embed_scgpt_prepareScgptInputs.py) · [CLI options](../../codes/embed_scgpt/embed_scgpt_scgptCli.py)

## What the encoder receives

Each row is the raw UMI count vector for one of the 7,720 barcodes used by PCA. The shared gene background has 29,852 symbols. For each cell, the tokenizer takes the expressed genes, bins their positive counts with the published quantile procedure and samples up to 1,199 genes. One additional token (`<cls>`) represents the cell. We seed tie-breaking and token selection per barcode so chunk boundaries preserve each cell’s input. Of the 7,720 cells, 7,716 exceed the token cap. The median cell expresses 3,000 genes on this background. RNA scores use the whole common background, so a marker used in an RNA score can be absent from the scGPT input to that cell. [Pinned embedding code](https://github.com/bowang-lab/scGPT/blob/cebd6fae655b9c585a4807daa3ac31bb764f06b4/scgpt/tasks/cell_emb.py) · [Pinned data collator](https://github.com/bowang-lab/scGPT/blob/cebd6fae655b9c585a4807daa3ac31bb764f06b4/scgpt/data_collator.py)

The loader verifies the checkpoint, vocabulary and configuration file digests, loads all 153 token, value and transformer tensors, and converts the 24 packed attention parameter names to the standard PyTorch names. The encoder runs in evaluation mode at float32 precision. It returns a 512-coordinate, unit-normalized cell embedding. An independent replay on the first 64 Norman barcodes compared the seeded gene tokens, binned values and outputs with the pinned upstream code. The tokens and values agreed exactly. The largest absolute coordinate difference between upstream CPU and local GPU inference was 0.00000030. [64-cell audit record](../../tests/tests_input/tests_input_scgptUpstreamParity.json) · [Verified loader](../../codes/embed_scgpt/embed_scgpt_loadScgptEncoder.py) · [Pinned upstream loader](https://github.com/bowang-lab/scGPT/blob/cebd6fae655b9c585a4807daa3ac31bb764f06b4/scgpt/utils/util.py)

## How to interpret the readout

Only the ridge readout learns from our RNA scores. Each of five fits uses 84 single-gene targets and 500 fitting control cells to predict the other 21 targets and a disjoint set of 500 reference controls. The three inner folds choose the ridge penalty on training targets. All six edges are correlations across the 105 held-out target responses. The encoder saw each perturbed cell’s expression at inference time. Prior exposure of the pretrained model to this exact Norman cohort is unknown. Differences between the readouts can reflect pretraining, token sampling, dimensionality and the readout fit. [Readout design](embed_notes_coResponseGraphs.md) · [RNA reference and PCA results](embed_notes_rnaPcaResults.md)

[Draft map](../README.md) · [Compute environments](../usage_notes/usage_notes_computeEnvironments.md)
