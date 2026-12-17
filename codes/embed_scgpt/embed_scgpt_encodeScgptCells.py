import numpy as np
from scipy import sparse
import torch
from torch.nn.utils.rnn import pad_sequence

from .scgpt_cell_tokens import scgpt_cell_tokens


@torch.inference_mode()
def encode_scgpt_cells(model, vocab, counts, genes, barcodes, batch_size=8, seed=4486):
    """Embed ordered raw-count rows with the frozen CLS encoder and return unit vectors."""
    genes = list(genes)
    barcodes = list(barcodes)
    if batch_size < 1 or not barcodes:
        raise ValueError("Embeddings require at least one cell and positive batch size")
    if counts.shape != (len(barcodes), len(genes)):
        raise ValueError("Cell and gene labels must match the dimensions of the raw counts")
    if len(set(genes)) != len(genes) or len(set(barcodes)) != len(barcodes):
        raise ValueError("Frozen gene symbols and barcodes must each be unique")
    gene_ids = np.array([vocab[gene] for gene in genes], dtype=np.int64)
    rows = sparse.csr_matrix(counts, copy=False)
    if not rows.has_canonical_format or np.any(rows.data == 0):
        rows = rows.copy()
        rows.sum_duplicates()
        rows.eliminate_zeros()
        rows.sort_indices()
    if not np.isfinite(rows.data).all() or np.any(rows.data <= 0) or np.any(rows.data != np.floor(rows.data)):
        raise ValueError("Frozen scGPT input must be nonnegative integer-valued raw counts")
    device = next(model.parameters()).device
    encoded = []
    for start in range(0, len(barcodes), batch_size):
        tokens, expressions = [], []
        for row in range(start, min(start + batch_size, len(barcodes))):
            positions = slice(rows.indptr[row], rows.indptr[row + 1])
            ids, values = scgpt_cell_tokens(
                gene_ids[rows.indices[positions]], rows.data[positions],
                vocab["<cls>"], barcodes[row], seed,
            )
            tokens.append(torch.from_numpy(ids))
            expressions.append(torch.from_numpy(values))
        ids = pad_sequence(tokens, batch_first=True, padding_value=vocab["<pad>"]).to(device)
        values = pad_sequence(expressions, batch_first=True, padding_value=-2).to(device)
        mask = ids.eq(vocab["<pad>"]) if any(len(t) != ids.shape[1] for t in tokens) else None
        combined = model.encoder(ids) + model.value_encoder(values.unsqueeze(-1).clamp(max=512))
        output = model.transformer_encoder(combined, src_key_padding_mask=mask)
        encoded.append(output[:, 0, :].contiguous().cpu().numpy())
    matrix = np.concatenate(encoded, axis=0)
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    if matrix.shape != (len(barcodes), 512) or not np.isfinite(norms).all() or np.any(norms <= 0):
        raise ValueError("Invalid scGPT CLS output shape or norm")
    return matrix / norms
