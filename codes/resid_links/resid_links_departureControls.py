from pathlib import Path

import numpy as np
import pandas as pd

from .retrieval_splits import retrieval_splits


def departure_controls(root: Path, data: dict, archive: dict, symbols, groups):
    """Refit local controls, check partner score parity, and retain only control program means."""
    results = {}
    for screen, d in data.items():
        indices = pd.Index(d["genes"]).get_indexer(symbols)
        for b in retrieval_splits(d, screen):
            if b["endpoint"] == "second_only":
                continue
            key = screen + str(b["split"])
            np.testing.assert_array_equal(archive[key+"_pairs"], b["pairs"])
            np.testing.assert_allclose(archive[key+"_score"], b["scores"]["partner"], atol=1e-10, rtol=0)
            np.testing.assert_array_equal(archive[key+"_direction"], b["signs"]["partner"])
            results[key+"_pairs"] = b["pairs"]
            for name in ("ridge","singles_tail"):
                signed = b["scores"][name]*b["signs"][name]
                results[key+"_"+name] = np.column_stack([signed[:,indices[g]].mean(1) for g in groups])
            print("Checked", key, flush=True)
    path = root/"data/program-panels/residual-networks/controls.npz"
    np.savez_compressed(path, **results)
    return results
