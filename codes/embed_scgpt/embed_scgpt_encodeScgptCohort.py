import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from .encode_scgpt_cells import encode_scgpt_cells
from .load_scgpt_encoder import load_scgpt_encoder


def encode_scgpt_cohort(inputs, work_dir, device, batch_size):
    """Verify the first 64 cells, then encode and cache the remaining cells in barcode order."""
    work_dir = Path(work_dir)
    model, vocab, audit = load_scgpt_encoder(work_dir.parent / "scgpt-human", device)
    cells, genes = inputs["cells"], inputs["genes"]
    if genes.symbol.map(vocab).tolist() != genes.vocab_id.tolist():
        raise ValueError("Checkpoint gene indices disagree with the frozen PCA vocabulary.")
    modules = ("encode_scgpt_cells.py", "scgpt_cell_tokens.py", "load_scgpt_encoder.py")
    source = Path(__file__).parent
    audit.update({
        "batch_size": batch_size, "seed_per_barcode": 4486, "sequence_cap_including_cls": 1200,
        "encoder_source_sha256": {m: hashlib.sha256((source / m).read_bytes()).hexdigest() for m in modules},
    })
    fingerprint = json.dumps([inputs["provenance"], audit], sort_keys=True).encode()
    cache = work_dir / hashlib.sha256(fingerprint).hexdigest()
    cache.mkdir(parents=True, exist_ok=True)
    chunks, records = [], []
    starts = [0, *range(64, len(cells), 512)]
    for start, end in zip(starts, [*starts[1:], len(cells)]):
        barcodes = cells.barcode.iloc[start:end].tolist()
        path = cache / f"cells-{start}-{end}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as saved:
                if barcodes != saved["barcodes"].tolist():
                    raise ValueError(f"Cached barcodes differ for rows {start} to {end}.")
                matrix = saved["embeddings"]
                seconds = float(saved["seconds"])
        else:
            t0 = perf_counter()
            matrix = encode_scgpt_cells(model, vocab, inputs["counts"][start:end],
                                        genes.symbol, barcodes, batch_size=batch_size)
            seconds = perf_counter() - t0
        if (matrix.shape != (len(barcodes), 512) or matrix.dtype != np.float32
                or not np.allclose(np.linalg.norm(matrix, axis=1), 1, rtol=0, atol=2e-5)):
            raise ValueError(f"Embedding shape, precision or unit norms failed at row {start}.")
        if not path.exists():
            with TemporaryDirectory(dir=cache) as temporary:
                staged = Path(temporary) / path.name
                np.savez(staged, embeddings=matrix, barcodes=np.asarray(barcodes), seconds=seconds)
                staged.replace(path)
        chunks.append(matrix)
        records.append({"row_start": start, "row_stop": end, "encoding_seconds": seconds})
        print(f"Verified {end:,}/{len(cells):,} scGPT embeddings", flush=True)
    return np.concatenate(chunks), {**audit, "chunks": records}
