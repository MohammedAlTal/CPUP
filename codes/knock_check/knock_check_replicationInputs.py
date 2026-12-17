from hashlib import sha256
import json

import numpy as np
import pandas as pd

from ..program_repeatability.review_inputs import RESIDUALS


def replication_inputs(root, measurements):
    """Verify the frozen Norman reference, Wessels eligibility and complete measured designs before scoring."""
    hashes = {
        "mkd/project/planning/external/wessels-rank-link-protocol.md": "179bdb837b6a2a10bdd257a5dcca65708dcdc2dc7628a3a5ec90c9057544ca4d",
        "results/wessels_freeze/pairs.csv": "f7377a30ea2a9e571dea0284e0708fb950b6843c7e6aaed07fd069d68326b0b3",
        "results/wessels_replication/arrays.csv": "1c153af07233c43c959e7ac6652f16214b668a9a07e6d5c6d144aff1cd785483",
        "results/program_repeatability/program-ranking.csv": "2dec96ad0520c58e2242711db8e824cf4f938536a3badbb62e72efe8c86b6ee9",
        "results/program_repeatability/networks/network-edges.csv": "96971053953e59e7fa5f103fd0f73e63d26e4f89a81482cd8705d9bd34724858",
        "results/shared_panel_freeze/endpoints.csv": "a66a1c7951c3d59750577ba81f14eee91752ce6982f98adb14f2c79f151b6d5b",
        "results/shared_panel_freeze/markers.csv": "6f0f30e3410e425e2c5760f956dd90d4c6e898aec0f5f37abd9f58ce030aa030"}
    for name, expected in hashes.items():
        if sha256((root / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Frozen replication input changed: {name}")
    source = root / "results"
    norman = pd.read_csv(source / "program_repeatability/program-ranking.csv", float_precision="round_trip")
    links = pd.read_csv(source / "program_repeatability/networks/network-edges.csv", float_precision="round_trip")
    links = links.loc[links.experiment.eq("split_cells") & links.view.eq("all_scales") & links.eligible]
    endpoints = pd.read_csv(source / "shared_panel_freeze/endpoints.csv").query("role == 'primary'")
    if (len(links) != 29 or not links.shared_markers.eq(0).all() or len(norman) != 32
            or set(norman.program_id) != set(endpoints.program_id)):
        raise ValueError("Expected 29 frozen disjoint-marker links and 32 primary programs.")
    pairs = pd.read_csv(source / "wessels_freeze/pairs.csv")
    pairs.index = pairs.target_a + "+" + pairs.target_b
    arrays = pd.read_csv(source / "wessels_replication/arrays.csv", usecols=["condition", "used"])
    lookup = dict(zip(pairs.target_a + "_" + pairs.target_b, pairs.index))
    order_ids = arrays.loc[arrays.used, "condition"].map(lookup)
    if len(pairs) != 136 or len(order_ids) != 86 or not order_ids.is_unique or order_ids.isna().any():
        raise ValueError("Expected the frozen 136 pairs and 86 eligible two-order pairs.")
    manifest = measurements / "measurement-manifest.json"
    receipt = json.loads(manifest.read_bytes())
    hashes["measurement-manifest.json"] = sha256(manifest.read_bytes()).hexdigest()
    datasets = []
    for filename, pair_ids, design in [
            ("full-residuals.csv.gz", pairs.index, {}),
            ("half-residuals.csv.gz", pairs.index, {"seed": list(range(4500,4510)), "half": ["A","B"]}),
            ("guide-order-residuals.csv.gz", order_ids, {"seed": [4500], "half": ["A","B"],
                                                         "assignment": ["primary","swapped"]})]:
        path = measurements / filename
        actual_hash = sha256(path.read_bytes()).hexdigest()
        if actual_hash != receipt["output_sha256"][filename]:
            raise ValueError(f"Inconsistent Wessels measurement hash for {filename}")
        hashes[filename] = actual_hash
        data = pd.read_csv(path, float_precision="round_trip")
        axes = {"pair_id": pair_ids, "program_id": endpoints.program_id, **design}
        expected_index = pd.MultiIndex.from_product(axes.values(), names=list(axes))
        actual_index = pd.MultiIndex.from_frame(data[list(axes)])
        if (not actual_index.is_unique or len(data) != len(expected_index)
                or not expected_index.isin(actual_index).all() or not np.isfinite(data[RESIDUALS]).all().all()
                or not data.development_fold.eq(data.pair_id.map(pairs.development_fold)).all()):
            raise ValueError(f"Incomplete or misaligned Wessels design in {filename}")
        datasets.append(data)
    return *datasets, norman, links, hashes
