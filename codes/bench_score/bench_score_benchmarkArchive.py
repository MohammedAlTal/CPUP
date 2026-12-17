import hashlib
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .benchmark_extract import benchmark_extract
from .benchmark_source import benchmark_source


ZENODO = "https://zenodo.org/api/records/16092690/files/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12328236.1/"
HASHES = {
    "double_perturbation_results_predictions.RDS": "299c94fd03890fc225bfd5ac33124723a50406945f7e30e6b0f18fc6006c6257",
    "double_perturbation_results_parameters.RDS": "79bfcf19c5458a6298c8f14f924e615c458f3db124c64104736ed6c790b89136",
    "41592_2025_2772_MOESM3_ESM.xlsx": "c9bd4d688b8ca8a3d3846593da3bab80cc2e65dbdbdc251a96b2bdcd05b75081",
    "41592_2025_2772_MOESM6_ESM.xlsx": "1f05ffc452445de659d9b0bb4b05c673892ce7a4f2657ea3098a7904f95f24b3",
}


def benchmark_archive(cache: Path):
    """Verify author and journal artifacts, then decode the original R objects and score sheets."""
    cache = cache.expanduser().resolve()
    cache.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cache) as tmp:
        stage = Path(tmp)
        for name, expected in HASHES.items():
            path = cache / name
            if not path.exists():
                url = ZENODO + name + "/content" if name.endswith(".RDS") else PMC + name
                subprocess.run(["curl", "--fail", "--location", "--retry", "2", "--max-time", "1650",
                                "--output", str(stage / name), url], check=True)
                path = stage / name
            with path.open("rb") as handle:
                if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
                    raise ValueError(f"Source checksum mismatch for {path}.")
            if path.parent == stage:
                path.replace(cache / name)
        genes, splits, vectors = benchmark_extract(cache, stage)
    reference = None
    for seed, split in splits.groupby("seed"):
        data = pd.DataFrame(vectors[f"{seed}-ground_truth"], index=split.perturbation, columns=genes).sort_index()
        if reference is None:
            reference = data
        elif not data.index.equals(reference.index) or not np.array_equal(data, reference):
            raise ValueError("Observed profiles differ between benchmark splits.")
    return reference, splits, benchmark_source(cache), vectors
