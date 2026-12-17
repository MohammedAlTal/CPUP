import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import numpy as np
import torch

from .compare_scgpt_programs import compare_scgpt_programs
from .encode_scgpt_cohort import encode_scgpt_cohort
from .fit_scgpt_readout import fit_scgpt_readout
from .plot_scgpt_readout import plot_scgpt_readout
from .plot_scgpt_relationships import plot_scgpt_relationships
from .prepare_scgpt_inputs import prepare_scgpt_inputs
from .response_figure_style import FIGURE_STYLE


def scgpt_analysis(data_dir: Path, pca_dir: Path, work_dir: Path, output_dir: Path,
                   device: str = "cuda", batch_size: int = 8) -> Path:
    """Embed the matched Norman cohort, fit target-held-out RNA readouts and publish the comparison."""
    data_dir, pca_dir, work_dir, output_dir = map(Path, (data_dir, pca_dir, work_dir, output_dir))
    if output_dir.resolve() in {p.resolve() for p in (data_dir, pca_dir, work_dir)}:
        raise ValueError("Choose an output directory separate from the input and working directories.")
    available = {"cpu": True, "mps": torch.backends.mps.is_available(), "cuda": torch.cuda.is_available()}
    if not available.get(device) or batch_size < 1:
        raise ValueError(f"Select an available device and a positive batch size. Available devices: {available}")
    inputs = prepare_scgpt_inputs(data_dir, pca_dir, work_dir)
    cells, scores = inputs["cells"], inputs["scores"]
    embeddings, audit = encode_scgpt_cohort(inputs, work_dir, device, batch_size)
    fits = fit_scgpt_readout(embeddings, cells.barcode, cells, scores, inputs["inner_folds"])
    comparisons = compare_scgpt_programs(cells, scores, fits["cell_predictions"], inputs["pca_shifts"],
                                          inputs["pca_metrics"], inputs["pca_relationships"])
    tables = {"embedding_barcodes": cells[["barcode"]], **fits, **comparisons}
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        (stage / "figures").mkdir()
        np.save(stage / "embeddings.npy", embeddings, allow_pickle=False)
        for name, table in tables.items():
            compact = name in {"readout_parameters", "cell_predictions"}
            filename = name.replace("_", "-") + (".csv.gz" if compact else ".csv")
            compression = {"method": "gzip", "mtime": 0} if compact else None
            table.to_csv(stage / filename, index=False, float_format="%.13g", compression=compression)
        with matplotlib.rc_context(FIGURE_STYLE):
            figures = {"program-relationships": plot_scgpt_relationships(comparisons["program_relationships"]),
                       "program-readout": plot_scgpt_readout(comparisons["program_metrics"])}
            for name, figure in figures.items():
                for ext in ("png", "svg"):
                    metadata = {"Software": "CDSE"} if ext == "png" else {"Creator": "CDSE", "Date": None}
                    figure.savefig(stage / "figures" / f"{name}.{ext}", dpi=180, metadata=metadata)
                figure.clear()
        hashes = {p.relative_to(stage).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
                  for p in sorted(stage.rglob("*")) if p.is_file()}
        manifest = {
            "version": "norman-frozen-scgpt-comparison-v1", "provenance": inputs["provenance"],
            "encoder": audit, "embedding_shape": list(embeddings.shape),
            "observations": "6,720 single-activation cells, 500 fitting S controls and 500 reference S controls.",
            "endpoint": "Lane-matched shifts in mean per-cell UCell scores from the frozen RNA/PCA pilot.",
            "readout": "Ridge with training-only coordinate scaling and the frozen PCA outer and inner target folds.",
            "ridge_grid": [0.1, 1.0, 10.0], "pretraining_overlap_with_Norman": "unknown",
            "table_rows": {name: len(table) for name, table in tables.items()},
            "packages": {k: version(k) for k in ("numpy", "pandas", "scipy", "matplotlib", "scikit-learn", "torch")},
            "python": platform.python_version(), "platform": platform.platform(), "sha256": hashes,
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*hashes, "manifest.json"]:
            dest = output_dir / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            (stage / name).replace(dest)
    return output_dir / "manifest.json"
