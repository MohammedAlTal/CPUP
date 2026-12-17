import hashlib
from importlib.metadata import version
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .masked_pca import masked_pca


def masking_pca_fits(inputs, removed, work_dir):
    """Cache the five-fold PCA fits by gene mask, verified data, fitting code and software versions."""
    files = ("masked_pca.py", "fit_pca_pilot.py", "fit_pca_readout.py", "normalize_pca_counts.py")
    code = {f: hashlib.sha256(Path(__file__).with_name(f).read_bytes()).hexdigest() for f in files}
    packages = {k: version(k) for k in ("numpy", "pandas", "scipy", "scikit-learn")}
    key = [inputs["provenance"], sorted(removed), code, packages]
    digest = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
    cache = Path(work_dir) / "pca" / digest
    names = ("cell_predictions", "outer_fits", "inner_fits", "ridge_validation")
    cache.parent.mkdir(parents=True, exist_ok=True)
    receipt = cache / "sha256.json"
    if not receipt.exists():
        fits = masked_pca(inputs, removed)
        cache.mkdir(exist_ok=True)
        with TemporaryDirectory(dir=cache) as scratch:
            hashes = {}
            for name in names:
                path = Path(scratch) / f"{name}.csv"
                fits[name].to_csv(path, index=False, float_format="%.17g")
                hashes[name] = hashlib.sha256(path.read_bytes()).hexdigest()
                path.replace(cache / path.name)
            temp = Path(scratch) / receipt.name
            temp.write_text(json.dumps(hashes, sort_keys=True))
            temp.replace(receipt)
    hashes = json.loads(receipt.read_bytes())
    tables = {}
    for name in names:
        path = cache / f"{name}.csv"
        if hashlib.sha256(path.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError(f"Unexpected cached PCA fit for {name}.")
        tables[name] = pd.read_csv(path, keep_default_na=False, float_precision="round_trip")
    return tables, digest
