import hashlib
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy import sparse

from .download_norman_files import download_norman_files
from .extract_pca_counts import extract_pca_counts
from .score_pca_cells import score_pca_cells
from .select_pca_cells import select_pca_cells


GEO_DIGESTS = {
    "features": "0dcba3cf4f3095b3fc1fa31b402c562bca7eea8d7d9ffd753e7b446dc37b9e3d",
    "barcodes": "49529cff274aada5757e0b5ce320133437282398a22af14afc314e16eecade66",
    "guides": "daf30337e7f6f07096d57e0d81db784bef00c87bd1fc927f018792c2f7af81e4",
    "matrix": "7af10888c29be7e5be0466af100dfd6c5f1bc87f6d7cbfcb48270248d3639120",
}
REVIEW_DIGESTS = {
    "single-and-control-counts.csv.gz": "d3d5cc9eb9a89d511f9b9d369dee87c8f0fd2d03e0aca8e5ab57566d436df19f",
    "panels.json": "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c",
}
VOCAB_URL = ("https://huggingface.co/wanglab/scGPT-human/resolve/"
             "a24c237737a40f3720f75abb555489e9fe753be6/vocab.json")
VOCAB_SHA256 = "acca93d114ca62c3f0f50debbd23e8c87f0714f4737764454f6b2b13f2e8580f"


def prepare_pca_inputs(data_dir: Path, review_dir: Path, work_dir: Path) -> dict:
    """Verify the Norman release, select the cells and common vocabulary, and score the matched raw counts."""
    data_dir, review_dir, work_dir = map(Path, (data_dir, review_dir, work_dir))
    files = download_norman_files(data_dir)
    sources = {**files, **{name: review_dir / name for name in REVIEW_DIGESTS}}
    for name, expected in {**GEO_DIGESTS, **REVIEW_DIGESTS}.items():
        with sources[name].open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Unexpected release file digest: {name}")
    work_dir.mkdir(parents=True, exist_ok=True)
    vocab_path = work_dir / "vocab.json"
    if not vocab_path.exists():
        with TemporaryDirectory(dir=work_dir) as scratch:
            downloaded = Path(scratch) / "vocab.json"
            subprocess.run(["curl", "--fail", "--silent", "--show-error", "--location", "--retry", "2",
                            "--connect-timeout", "15", "--output", str(downloaded), VOCAB_URL], check=True)
            if hashlib.sha256(downloaded.read_bytes()).hexdigest() != VOCAB_SHA256:
                raise ValueError("Downloaded scGPT vocabulary differs from the pinned revision.")
            downloaded.replace(vocab_path)
    vocab_bytes = vocab_path.read_bytes()
    if hashlib.sha256(vocab_bytes).hexdigest() != VOCAB_SHA256:
        raise ValueError("The local vocabulary differs from the pinned scGPT revision.")
    vocab = json.loads(vocab_bytes)
    features = pd.read_csv(files["features"], sep="\t", names=["ensembl_id", "symbol"],
                           dtype=str, keep_default_na=False)
    barcodes = pd.Index(pd.read_csv(files["barcodes"], header=None, dtype=str)[0])
    unique = features.symbol.ne("") & ~features.symbol.duplicated(keep=False)
    genes = features.loc[unique & features.symbol.isin(vocab)].copy()
    genes["vocab_id"] = genes.symbol.map(vocab)
    panels = {p["id"]: p["markers"] for p in json.loads(sources["panels.json"].read_text())["panels"]
              if p["role"] == "primary"}
    marker_rows = [(panel, gene, int((features.symbol == gene).sum()), gene in vocab, gene in set(genes.symbol))
                   for panel, members in panels.items() for gene in members]
    coverage = pd.DataFrame(marker_rows, columns=["panel_id", "marker", "geo_feature_rows", "in_vocabulary",
                                                  "in_common_background"])
    if len(coverage) != 21 or not coverage.in_common_background.all() or not barcodes.is_unique:
        raise ValueError("Check barcode uniqueness and coverage of the 21 signed markers.")
    metadata = ["barcode", "gemgroup", "construct", "single_target", "condition_role", "library_umis"]
    markers = list(coverage.marker)
    source = pd.read_csv(sources["single-and-control-counts.csv.gz"], usecols=[*metadata, *markers],
                         keep_default_na=False)
    cells = select_pca_cells(source[metadata])
    identity = {"matrix_sha256": GEO_DIGESTS["matrix"], "vocabulary_sha256": VOCAB_SHA256,
                "cells_sha256": hashlib.sha256(cells.to_csv(index=False).encode()).hexdigest(),
                "genes_sha256": hashlib.sha256(genes.to_csv(index=False).encode()).hexdigest()}
    prefix = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    cache = work_dir / f"counts-{prefix}.npz"
    receipt = cache.with_suffix(".sha256")
    if cache.exists() and receipt.exists():
        with cache.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != receipt.read_text().strip():
                raise ValueError("The cached count slice is corrupted; remove it and rerun.")
        counts = sparse.load_npz(cache).tocsr()
    else:
        counts = extract_pca_counts(files["matrix"], features, barcodes, genes, cells)
        with TemporaryDirectory(dir=work_dir) as scratch:
            tmp = Path(scratch) / "counts.npz"
            sparse.save_npz(tmp, counts)
            with tmp.open("rb") as handle:
                digest = hashlib.file_digest(handle, "sha256").hexdigest()
            tmp.with_suffix(".sha256").write_text(digest + "\n")
            tmp.replace(cache)
            tmp.with_suffix(".sha256").replace(receipt)
    if counts.shape != (len(cells), len(genes)):
        raise ValueError("Cached count dimensions disagree with the selected cells and genes.")
    marker_columns = pd.Index(genes.symbol).get_indexer(markers)
    if not np.array_equal(counts[:, marker_columns].toarray(), source.set_index("barcode").loc[cells.barcode, markers]):
        raise ValueError("The 21 selected marker columns disagree with the signed per-cell counts.")
    scores = score_pca_cells(counts, cells, genes, panels)
    provenance = {**identity, "geo_sha256": GEO_DIGESTS, "review_sha256": REVIEW_DIGESTS, "vocabulary_url": VOCAB_URL,
                  "geo_features": len(features), "vocabulary_entries": len(vocab), "common_genes": len(genes),
                  "ambiguous_geo_feature_rows": int(features.symbol.duplicated(keep=False).sum()),
                  "cells": len(cells), "nonzero_counts": counts.nnz, "sample_seed": 4483, "fold_seed": 4484,
                  "score": "pyucell 0.8.0, CPU, 1500 maximum rank, average ties, one worker"}
    return {"counts": counts, "cells": cells, "genes": genes.reset_index(drop=True), "scores": scores,
            "marker_coverage": coverage, "provenance": provenance}
