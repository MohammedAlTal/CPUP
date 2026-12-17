from pathlib import Path

import numpy as np
import pandas as pd

from .fit_scgpt_readout import fit_scgpt_readout
from .load_scgpt_encoder import load_scgpt_encoder
from .masked_embeddings import masked_embeddings
from .masking_pca_fits import masking_pca_fits
from .masking_token_audit import masking_token_audit
from .summarize_pca_pilot import summarize_pca_pilot


def masking_readouts(inputs, masks, work_dir, device, batch_size):
    """Fit both readouts under identical masks and verify all target, fold and measured RNA identities."""
    model, vocab, audit = load_scgpt_encoder(Path(work_dir).parent / "scgpt-human", device)
    cells, scores = inputs["cells"], inputs["scores"]
    arm_tables, tokens, receipts = {}, [], {}
    baseline = None
    key = ["target", "fold", "panel_id", "n_cells", "n_lanes"]
    reference = inputs["pca_shifts"].set_index(key, verify_integrity=True).sort_index()
    for name, removed in masks.items():
        print(f"{name} · scGPT on {device}", flush=True)
        emb, ids, encoder_key = masked_embeddings(inputs, model, vocab, audit, removed, work_dir, batch_size)
        if name == "unmasked":
            baseline = ids
        check = masking_token_audit(inputs, baseline, ids, removed, masks["markers"])
        tokens.append({"mask": name, **check})
        scgpt = fit_scgpt_readout(emb, cells.barcode, cells, scores, inputs["inner_folds"])
        print(f"{name} · nested PCA", flush=True)
        pca, pca_key = masking_pca_fits(inputs, removed, work_dir)
        receipts[name] = {"scgpt": encoder_key, "pca": pca_key}
        for method, fits in (("pca", pca), ("scgpt", scgpt)):
            tables = summarize_pca_pilot(cells, scores, fits["cell_predictions"])
            shifts = tables["target_shifts"].set_index(key, verify_integrity=True).sort_index()
            if (not shifts.index.equals(reference.index)
                    or not np.allclose(shifts.measured_shift, reference.measured_shift, rtol=0, atol=1e-11)):
                raise ValueError("A readout changed the held-out RNA shifts or cell assignments.")
            if method == "pca" and name == "unmasked":
                if not np.allclose(shifts.pca_shift, reference.pca_shift, rtol=0, atol=1e-6):
                    raise ValueError("Unmasked PCA no longer reproduces the original pilot.")
            for table in ("target_shifts", "program_metrics", "program_relationships",
                          "cell_predictions", "outer_fits", "ridge_validation"):
                frame = tables[table] if table in tables else fits[table]
                frame = frame.rename(columns={"pca_shift": "predicted_shift", "pca_rho": "predicted_rho"})
                arm_tables.setdefault(table, []).append(frame.assign(model=method, mask=name))
    results = {k: pd.concat(v, ignore_index=True) for k, v in arm_tables.items()}
    results["token_audit"] = pd.DataFrame(tokens)
    return results, audit, receipts
