import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

from ..random_family_features.eligible_genes import eligible_genes
from ..random_family_features.marker_permutation import marker_permutation
from ..random_family_features.matching_strata import matching_strata
from ..random_family_features.parent_shifts import parent_shifts
from .discover_coresponse import discover_coresponse
from .matched_panel_scores import matched_panel_scores


def iter_holdout_panels(root, held_targets):
    """Discover panels without each named single, then measure its RNA using the frozen memberships."""
    root = Path(root)
    qc = eligible_genes(root, "norman")
    genes = qc.index.to_numpy(dtype=str)
    if len(genes) != 7089:
        raise ValueError("The registered nonanchor gene universe must contain 7,089 genes.")
    with np.load(root / "results/random_family_inputs/norman.npz", allow_pickle=False) as archive:
        targets = archive["targets"]
        np.testing.assert_array_equal(archive["genes"], genes)
        shifts = parent_shifts(archive)[0].copy()
    with np.load(root / "results/family_inputs/norman.npz", allow_pickle=False) as archive:
        np.testing.assert_array_equal(archive["targets"], targets)
    if len(targets) != 105 or len(set(targets)) != 105:
        raise ValueError("Expected the frozen 105-single axis.")
    strata = matching_strata(genes, qc.norman_detection_fraction.to_numpy(), np.log2(1 + qc.norman_control_cpm.to_numpy()))
    donors = np.stack([marker_permutation("norman", i, strata) for i in range(500)])
    archived = pd.read_csv(root / "results/random_family_models/norman-matching.csv.gz",
                           usecols=["draw", "family", "donor_hash"])
    expected = archived.loc[archived.family.eq("E_coresponse")].set_index("draw", verify_integrity=True).sort_index()
    hashes = [hashlib.sha256(draw.tobytes()).hexdigest() for draw in donors]
    np.testing.assert_array_equal(expected.index, np.arange(500))
    np.testing.assert_array_equal(expected.donor_hash, hashes)
    for held in held_targets:
        if held is None:
            train = np.ones(len(targets), dtype=bool)
        else:
            train = targets != held
            if train.sum() != 104:
                raise ValueError(f"Target missing or nonunique: {held}.")
        panel = discover_coresponse(shifts[train], genes)
        training_hash = hashlib.sha256("\n".join(targets[train]).encode()).hexdigest()
        panel = panel.assign(symbol=qc.norman_symbol.to_numpy()[panel.gene_index],
                             n_discovery_singles=int(train.sum()), training_targets_sha256=training_hash,
                             n_eligible_genes=len(genes))
        yield held, matched_panel_scores(shifts, panel, donors), panel
