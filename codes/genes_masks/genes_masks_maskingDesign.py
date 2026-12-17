import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def masking_design(inputs, pca_dir):
    """Match each marker to three random non-target genes using only the fitting controls."""
    source = Path(pca_dir) / "marker-coverage.csv"
    manifest = json.loads((source.parent / "manifest.json").read_bytes())
    if hashlib.sha256(source.read_bytes()).hexdigest() != manifest["sha256"][source.name]:
        raise ValueError("The marker set differs from the frozen PCA reference.")
    markers = pd.read_csv(source)
    genes = pd.Index(inputs["genes"].symbol)
    cells = inputs["cells"]
    fitting = cells.role.eq("fit_control").to_numpy()
    counts = inputs["counts"][fitting]
    masked = genes.get_indexer(markers.marker)
    if (len(set(masked)) != 21 or len(masked) != 21 or min(masked) < 0 or fitting.sum() != 500
            or set(markers.marker).intersection(cells.target)):
        raise ValueError("Masking requires 21 distinct non-target markers and 500 fitting controls.")
    abundance = np.asarray(counts.sum(axis=0)).ravel() / counts.shape[0]
    detection = counts.getnnz(axis=0) / counts.shape[0]
    features = np.log(np.column_stack((abundance, detection)) + 0.5 / counts.shape[0])
    allowed = (detection > 0) & ~genes.isin(cells.target) & ~genes.isin(markers.marker)
    rng = np.random.default_rng(4541)
    masks = {"unmasked": [], "markers": markers.marker.tolist()}
    records = []
    for index in range(1, 4):
        name = f"random_{index:02d}"
        masks[name] = []
        for k in rng.permutation(len(masked)):
            j = masked[k]
            distance = np.linalg.norm(features - features[j], axis=1)
            nearest = np.argsort(np.where(allowed, distance, np.inf), kind="stable")[:8]
            if not allowed[nearest].all():
                raise ValueError("Insufficient distinct controls for random gene matching.")
            selected = int(rng.choice(nearest))
            allowed[selected] = False
            masks[name].append(genes[selected])
            records.append({"mask": name, "panel_id": markers.panel_id.iloc[k], "marker": genes[j],
                            "matched_gene": genes[selected], "marker_mean": abundance[j],
                            "matched_mean": abundance[selected], "marker_detection": detection[j],
                            "matched_detection": detection[selected], "log_distance": distance[selected]})
    return masks, pd.DataFrame(records)
