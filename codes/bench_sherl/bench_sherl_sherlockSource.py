import hashlib
import io
import json
import shutil
import tempfile
import urllib.request
from pathlib import Path

import pandas as pd


CODE = "0579300fba51b2a2a6189820489a5ddb04408e5f"
PAPER = "c8c7a3b05c6757a3398c29ceac8918d37afbec02"
BASE = f"https://raw.githubusercontent.com/azizilab/SHERLOCK/{CODE}/docs/tutorials"
SOURCE = {
    "Norman_2019.h5ad": "https://drive.usercontent.google.com/download?id=16A6GSoFtAt8LHbq0OnWGAcryjS7qS9WA&export=download&confirm=t",
    "norman_genetic_interactions.csv": BASE + "/data/norman_genetic_interactions.csv",
    "combinatorial_perturbations.ipynb": BASE + "/combinatorial_perturbations.ipynb",
    "1_norman_analysis.ipynb": f"https://raw.githubusercontent.com/azizilab/SHERLOCK_Reproducibility/{PAPER}/scripts/norman/1_norman_analysis.ipynb",
}
SHA256 = {
    "Norman_2019.h5ad": "b679c157fea550ef5be4dad91da9dff1f5d8287313ad3f3537f6cf14d4bcd434",
    "norman_genetic_interactions.csv": "120028c4e3e1a64b680377a01da4c66b6c3c2821e27b323aea3b40c5eda9e72a",
    "combinatorial_perturbations.ipynb": "632ca6b7fb5eb1382a9b34eaf2cca70852c4c931f03486d7f7ae5ac9604b950f",
    "1_norman_analysis.ipynb": "d9a10d7aa37d54bb32d78cbbd19db762dce27a4765ff054ad6cdc74f1ae546f4",
}


def sherlock_source(cache: Path):
    """Verify the original files and read only saved numeric output from the lab notebooks."""
    cache.mkdir(parents=True, exist_ok=True)
    records = []
    for name, url in SOURCE.items():
        path = cache / name
        with tempfile.TemporaryDirectory(dir=cache) as temp:
            source = path if path.exists() else Path(temp) / name
            if not source.exists():
                with urllib.request.urlopen(url, timeout=120) as remote, source.open("wb") as dest:
                    shutil.copyfileobj(remote, dest, length=2**20)
            with source.open("rb") as data:
                if hashlib.file_digest(data, "sha256").hexdigest() != SHA256[name]:
                    raise ValueError(f"Unexpected SHERLOCK source file: {name}")
            if source != path:
                source.replace(path)
        if not name.endswith(".ipynb"):
            continue
        for cell in json.loads(path.read_text())["cells"]:
            for result in cell.get("outputs", []):
                text = "".join(result.get("data", {}).get("text/plain", []))
                if name == "1_norman_analysis.ipynb" and text.split()[:6] == [
                        "run", "ate_all", "ate_single", "ate_combo", "ate_held", "effect_size_r"]:
                    table = pd.read_csv(io.StringIO(text), sep=r"\s+")
                    records.extend(("manuscript", int(row.run), row.ate_held) for row in table.itertuples())
                if name == "combinatorial_perturbations.ipynb" and text.strip().startswith("Pearson r\n"):
                    records.extend(("tutorial", 0, float(line.split()[-1]))
                                   for line in text.splitlines() if line.startswith("held-out pairs"))
    return pd.DataFrame(records, columns=["source", "run", "pooled_pearson"])
