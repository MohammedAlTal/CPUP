import hashlib
import json

import numpy as np
import pandas as pd

from ..ensemble_display import PRIMARY_PROGRAMS
from ..error_norman_cells import error_norman_cells
from ..variance_measure_cli import INPUT_SHA256


def allowed_cells(root):
    """Resolve verified single, S, development-double and D barcode lists before indexing any RNA."""
    pair_path = root / "results/pair_split/pairs.csv"
    if hashlib.sha256(pair_path.read_bytes()).hexdigest() != INPUT_SHA256["results/pair_split/pairs.csv"]:
        raise ValueError("Development pair metadata differ from the frozen split.")
    pairs = pd.read_csv(pair_path).query("split == 'development'").sort_values(
        ["target_a", "target_b"], ignore_index=True)
    pairs["pair_id"] = pairs.target_a + "+" + pairs.target_b
    pairs["development_fold"] = pairs.development_fold.astype(int)
    if len(pairs) != 104 or pairs.pair_id.duplicated().any() or sorted(pairs.development_fold.value_counts()) != [20,21,21,21,21]:
        raise ValueError("Expected 104 unique pairs and their five frozen folds.")
    shared = root / "results/shared_programs"
    support_path = shared / "norman-target-support.csv"
    receipt = json.loads((shared / "manifest.json").read_text())
    if hashlib.sha256(support_path.read_bytes()).hexdigest() != receipt["output_sha256"][support_path.name]:
        raise ValueError("Single-target support differs from the audited release.")
    support = pd.read_csv(support_path).set_index("target")
    expected = {"panels": PRIMARY_PROGRAMS, "targets": support.index}
    single, double, _ = error_norman_cells(root, expected)
    if not set(single.condition_role) == {"S_control", "single"}:
        raise ValueError("Unexpected source role among the single-activation barcodes.")
    if not np.array_equal(single.loc[single.condition_role.eq("single")].groupby("single_target").size(), support.n_cells):
        raise ValueError("Single-target counts differ from their frozen release.")
    single["condition"] = single.single_target
    double["condition_role"] = np.where(double.condition_id.eq(-1), "D_control", "development")
    treated = double.condition_role.eq("development")
    # Integer condition IDs were assigned after sorting the frozen pair tuples.
    if not np.array_equal(double.loc[treated].groupby("condition_id").size().reindex(pairs.index), pairs.n_cells):
        raise ValueError("A development double has changed cell support.")
    double["condition"] = double.condition_id.map(pairs.pair_id).fillna("")
    for row in double.loc[treated, ["condition", "guide_identity"]].drop_duplicates().itertuples(index=False):
        guide_targets = row.guide_identity.split("__")[0].split("_")
        if sorted(guide_targets) != sorted(row.condition.split("+")):
            raise ValueError(f"Assigned development parent IDs disagree with guide identity {row.guide_identity}.")
    fields = ["barcode", "gemgroup", "condition", "condition_role", "library_umis"]
    cells = pd.concat([single[fields], double[fields]], ignore_index=True)
    if cells.barcode.duplicated().any() or len(support) != 105 or (cells.library_umis <= 0).any():
        raise ValueError("Invalid whitelisted cells or target count.")
    return cells, pairs
