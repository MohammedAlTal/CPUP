import hashlib
from importlib.metadata import version
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import torch

from .masking_contrasts import masking_contrasts
from .masking_design import masking_design
from .masking_readouts import masking_readouts
from .masking_summary import masking_summary
from .plot_mask_contrasts import plot_mask_contrasts
from .plot_mask_readout import plot_mask_readout
from .plot_mask_relationships import plot_mask_relationships
from .prepare_scgpt_inputs import prepare_scgpt_inputs
from .response_figure_style import FIGURE_STYLE


def masking_analysis(data_dir, pca_dir, work_dir, output_dir, device, batch_size=8):
    """Reconstruct the frozen inputs and publish the matched RNA recovery and relationship comparisons."""
    output = Path(output_dir)
    available = {"cpu": True, "mps": torch.backends.mps.is_available(), "cuda": torch.cuda.is_available()}
    if not available.get(device) or batch_size < 1:
        raise ValueError(f"Select an available device and positive batch size. Available devices: {available}")
    if output.resolve() in {Path(p).resolve() for p in (data_dir, pca_dir, work_dir)}:
        raise ValueError("Use a separate directory for masking results.")
    inputs = prepare_scgpt_inputs(data_dir, pca_dir, work_dir)
    masks, matches = masking_design(inputs, pca_dir)
    tables, audit, cache = masking_readouts(inputs, masks, work_dir, device, batch_size)
    tables["matches"] = matches
    tables["summary"] = masking_summary(tables["program_metrics"], tables["program_relationships"])
    print("Comparing forecasts on 5,000 paired target resamples", flush=True)
    tables["contrasts"] = masking_contrasts(tables["target_shifts"])
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as scratch, mpl.rc_context(FIGURE_STYLE):
        stage = Path(scratch)
        for key, table in tables.items():
            zipped = key == "cell_predictions"
            path = stage / (key.replace("_", "-") + (".csv.gz" if zipped else ".csv"))
            compression = {"method": "gzip", "mtime": 0} if zipped else None
            table.to_csv(path, index=False, float_format="%.16g", compression=compression)
        figures = stage / "figures"
        figures.mkdir()
        for name, draw, key in (("relationships", plot_mask_relationships, "program_relationships"),
                                ("readout", plot_mask_readout, "program_metrics"),
                                ("contrasts", plot_mask_contrasts, "contrasts")):
            fig = draw(tables[key])
            fig.savefig(figures / f"{name}.png", dpi=400, metadata={"Software": "CDSE"})
            fig.savefig(figures / f"{name}.svg", metadata={"Date": None, "Creator": "CDSE"})
            fig.clear()
        hashes = {p.relative_to(stage).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted(stage.rglob("*")) if p.is_file()}
        receipt = {
            "version": "norman-matched-masking-v1", "provenance": inputs["provenance"],
            "marker_sha256": hashlib.sha256((Path(pca_dir) / "marker-coverage.csv").read_bytes()).hexdigest(),
            "encoder": audit, "batch_size": batch_size, "cache_fingerprints": cache,
            "cohort": "7,720 cells, 105 single-gene targets, 500 fit and 500 reference controls.",
            "labels": "Unchanged full-background UCell shifts versus lane-matched reference controls.",
            "matching": "Seed 4541. Sample from the eight nearest available genes on log mean UMI and log "
                        "detection (+0.001) in fit controls, excluding the targets, markers and prior matches.",
            "excluded_symbols": masks,
            "tokenization": "Seed 4542 per barcode. Independent priorities and tie draws on the full gene axis. "
                            "Remove before binning and take the top 1,199 retained expressed genes, plus CLS.",
            "fits": "Training-only centered 32-PC PCA or frozen 512-D scGPT. Refit standardization and ridge "
                    "with three inner and five outer target folds on the original assignments.",
            "ridge_grid": [0.1, 1, 10], "pretraining_overlap_with_Norman": "unknown",
            "contrasts": "5,000 paired resamples of 105 targets, seed 4543. Fits and three control masks fixed.",
            "packages": {k: version(k) for k in ("numpy", "pandas", "scipy", "matplotlib", "scikit-learn", "torch")},
            "table_rows": {k: len(t) for k, t in tables.items()}, "sha256": hashes,
        }
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*hashes, "manifest.json"]:
            dest = output / name
            dest.parent.mkdir(exist_ok=True, parents=True)
            (stage / name).replace(dest)
    return output / "manifest.json"
