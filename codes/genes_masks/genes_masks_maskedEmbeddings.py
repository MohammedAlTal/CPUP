import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch
from torch.nn.utils.rnn import pad_sequence

from .masked_tokens import masked_tokens


@torch.inference_mode()
def masked_embeddings(inputs, model, vocab, audit, removed, work_dir, batch_size):
    """Encode a paired mask in resumable chunks and record which expressed genes occupy token slots."""
    genes, cells, counts = inputs["genes"], inputs["cells"], inputs["counts"]
    gene_ids = genes.vocab_id.to_numpy(dtype=np.int64)
    exclude = genes.symbol.isin(removed).to_numpy()
    if (exclude.sum() != len(removed) or len(removed) not in (0, 21) or batch_size < 1
            or genes.symbol.map(vocab).tolist() != gene_ids.tolist()):
        raise ValueError("Masked genes, batch size or frozen scGPT vocabulary disagree.")
    sources = {f: hashlib.sha256(Path(__file__).with_name(f).read_bytes()).hexdigest()
               for f in ("masked_embeddings.py", "masked_tokens.py", "load_scgpt_encoder.py")}
    key = [audit, inputs["provenance"], sorted(removed), batch_size, sources]
    fingerprint = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
    folder = Path(work_dir) / "embeddings" / fingerprint
    folder.mkdir(exist_ok=True, parents=True)
    device = next(model.parameters()).device
    result = np.empty((len(cells), 512), dtype=np.float32)
    token_ids = np.full((len(cells), 1199), -1, dtype=np.int32)
    for start in range(0, len(cells), 512):
        stop = min(start + 512, len(cells))
        path = folder / f"{start}-{stop}.npz"
        barcodes = np.asarray(cells.barcode.iloc[start:stop].tolist())
        if path.exists():
            with np.load(path, allow_pickle=False) as saved:
                if not np.array_equal(barcodes, saved["barcodes"]):
                    raise ValueError("The order of the masked cells changed.")
                result[start:stop] = saved["embeddings"]
                token_ids[start:stop] = saved["ids"]
        else:
            for first in range(start, stop, batch_size):
                last = min(first + batch_size, stop)
                tokens, values = [], []
                for row in range(first, last):
                    positions = slice(counts.indptr[row], counts.indptr[row + 1])
                    ids, levels = masked_tokens(counts.indices[positions], counts.data[positions],
                                                barcodes[row - start], gene_ids, vocab["<cls>"], exclude)
                    token_ids[row, :len(ids)-1] = ids[1:]
                    tokens.append(torch.from_numpy(ids))
                    values.append(torch.from_numpy(levels))
                ids = pad_sequence(tokens, batch_first=True, padding_value=vocab["<pad>"]).to(device)
                bins = pad_sequence(values, batch_first=True, padding_value=-2).to(device)
                pad = ids.eq(vocab["<pad>"]) if any(len(t) != ids.shape[1] for t in tokens) else None
                vector = model.encoder(ids) + model.value_encoder(bins.unsqueeze(-1).clamp(max=512))
                output = model.transformer_encoder(vector, src_key_padding_mask=pad)
                embedding = output[:, 0, :].contiguous().cpu().numpy()
                result[first:last] = embedding / np.linalg.norm(embedding, axis=1, keepdims=True)
            if not np.allclose(np.linalg.norm(result[start:stop], axis=1), 1, atol=2e-5, rtol=0):
                raise ValueError("Invalid masked CLS embedding.")
            with TemporaryDirectory(dir=folder) as tmp:
                staged = Path(tmp) / path.name
                np.savez(staged, embeddings=result[start:stop], ids=token_ids[start:stop], barcodes=barcodes)
                staged.replace(path)
            print(f"Encoded {stop:,} / {len(cells):,} cells", flush=True)
    if (np.isin(token_ids, gene_ids[exclude]).any()
            or not np.allclose(np.linalg.norm(result, axis=1), 1, atol=2e-5, rtol=0)):
        raise ValueError("A masked gene reached scGPT or an embedding has invalid norm.")
    return result, token_ids, fingerprint
