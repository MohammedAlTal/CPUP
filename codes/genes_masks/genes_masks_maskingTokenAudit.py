import numpy as np


def masking_token_audit(inputs, original, current, removed, markers):
    """Check masked slots, unchanged token order and the exact number of replacement genes per cell."""
    symbols = inputs["genes"]
    genes = symbols.vocab_id.to_numpy()
    cut = symbols.symbol.isin(removed).to_numpy()
    marker_ids = genes[symbols.symbol.isin(markers)]
    counts = inputs["counts"]
    expressed = counts.getnnz(axis=1)
    lost = counts[:, cut].getnnz(axis=1)
    was_selected = np.isin(original, genes[cut])
    kept = (original != -1) & ~was_selected
    lengths = (current != -1).sum(axis=1)
    shared = kept.sum(axis=1)
    if (not np.array_equal(lengths, np.minimum(1199, expressed - lost))
            or np.any(lengths < shared) or np.isin(current, genes[cut]).any()
            or not np.array_equal(original[kept], current[np.arange(1199) < shared[:, None]])):
        raise ValueError("Masking changed the order of retained tokens or leaked a deleted gene.")
    return {"cells": len(current), "genes_removed": len(removed),
            "mean_detected_removed": lost.mean(), "mean_removed_from_slots": was_selected.sum(axis=1).mean(),
            "cells_losing_tokens": int(was_selected.any(axis=1).sum()),
            "mean_replacement_genes": (lengths - shared).mean(), "mean_retained_slots": shared.mean(),
            "mean_markers_in_input": np.isin(current, marker_ids).sum(axis=1).mean(),
            "above_cap_after_removal": int((expressed - lost > 1199).sum()),
            "removed_tokens_remaining": 0, "retained_order_verified": True}
