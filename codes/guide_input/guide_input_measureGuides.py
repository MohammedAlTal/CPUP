"""Reconstruct the two frozen Wessels RNA panels on mixed and reciprocal guides for the same 86 pairs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from ..family_inputs.control_genes import GEO
from ..rotation_inputs.measure_assays import MARKERS_SHA256
from .fixed_truth_views import fixed_truth_views
from .guide_cells import guide_cells
from .guide_repeatability import guide_repeatability
from .guide_score_views import guide_score_views


def measure_guides(root, output, archive=GEO):
    """Rebuild registered views, verify legacy values and publish the 86-pair measured inputs and audits."""
    result = root / "results"
    markers_path = result / "rotation_inputs/assay-markers.csv"
    if sha256(markers_path.read_bytes()).hexdigest() != MARKERS_SHA256:
        raise ValueError("Assay markers changed from the seven-panel rotation freeze.")
    panels = ["original", "cell_cycle"]
    scenarios = ["matched_mixed", "guide_primary", "guide_swapped"]
    register = pd.read_csv(markers_path)
    register = register.loc[register.panel.isin(panels)]
    order = pd.MultiIndex.from_product([panels, [0, 1]], names=["panel", "score_index"])
    labels = register.drop_duplicates(["panel", "score_index"]).set_index(["panel", "score_index"]).loc[order]
    score_names = labels.program.to_numpy(dtype=str).reshape(2, 2)
    measurement = register.pivot(index="stable_gene_id", columns=["panel", "score_index"], values="weight")
    measurement = measurement.loc[:, order]
    measurement.columns = score_names.flatten()
    anchor_path = result / "cross_panel_inputs/marker-design.csv"
    marker_map = pd.read_csv(anchor_path).query("panel_role == 'hidden' and retained")
    hidden_weights = marker_map.pivot(index="stable_gene_id", columns="program_id", values="scoring_weight")
    if measurement.index.nunique() != 26 or not measurement.index.intersection(hidden_weights.index).empty:
        raise ValueError("Incorrect marker budget or measured/hidden overlap.")

    pairs_path = result / "cross_panel_inputs/wessels.npz"
    rotation_path = result / "rotation_inputs/wessels.npz"
    with np.load(pairs_path) as old, np.load(rotation_path) as rotating:
        idx = old["guide_pair_idx"]
        pair_ids, folds = old["pair_ids"][idx], old["folds"][idx]
        hidden_idx = np.flatnonzero(~np.isin(old["programs"], old["centers"]))
        hidden = old["programs"][hidden_idx]
        if len(idx) != 86 or len(set(idx)) != 86 or len(hidden) != 30 or set(folds) != {1,2,3,4,5}:
            raise ValueError("The registered guide cohort or hidden scores changed.")
        np.testing.assert_array_equal(rotating["pair_ids"][idx], pair_ids)
        np.testing.assert_array_equal(rotating["score_names"][:2], score_names)
        np.testing.assert_array_equal(rotating["folds"][idx], folds)
        ref_cells = np.concatenate([old["half_double_cells"][0][:,idx][None], old["guide_double_cells"]])
        old_mixed = np.take(rotating["half_double"], idx, axis=1)[:, :, :2, :]
        orig_pos = pd.Index(old["programs"]).get_indexer(score_names[0])
        old_center = np.take(old["guide_double"], orig_pos, axis=-1)
        old_hid = np.take(old["guide_double"], hidden_idx, axis=-1)
        mixed_hidden = np.take(np.take(old["half_double"][0], idx, axis=1), hidden_idx, axis=-1)
    weights = pd.concat([measurement, hidden_weights.loc[:, hidden]], axis=1).fillna(0).sort_index()
    np.testing.assert_allclose(weights.sum(), 1.)
    cells, counts, support = guide_cells(root, pair_ids, weights.index, archive)
    prior_audit = pd.read_csv(result / "cross_panel_inputs/wessels-partitions.csv")
    measured, sizes, audit = guide_score_views(cells, counts, weights, pair_ids, prior_audit)
    primary = measured[..., :4].reshape(3, 2, 86, 2, 2)
    np.testing.assert_array_equal(sizes, ref_cells)
    np.testing.assert_array_equal(sizes[1].T, support.to_numpy())
    checks = dict(original_guide=np.max(np.abs(primary[1:,:,:,0] - old_center)),
                  both_mixed=np.max(np.abs(primary[0] - old_mixed)),
                  hidden_guide=np.max(np.abs(measured[1:,:,:,4:] - old_hid)),
                  hidden_mixed=np.max(np.abs(measured[0,:,:,4:] - mixed_hidden)))
    if max(checks.values()) > 1e-10:
        raise ValueError(f"Registered native RNA scores changed: {checks}")
    fixed, depth_audit = fixed_truth_views(cells, counts, weights, pair_ids)
    arrays = dict(measured=primary, n_cells=sizes, panels=np.array(panels), scenarios=np.array(scenarios),
                  pair_ids=pair_ids, folds=folds, guide_pair_idx=idx, score_names=score_names, hidden_programs=hidden,
                  **fixed)
    qc = guide_repeatability(primary, panels, score_names, scenarios)
    inputs = [markers_path, anchor_path, pairs_path, rotation_path, result / "wessels_freeze/pairs.csv",
              result / "cross_panel_inputs/wessels-partitions.csv", result / "wessels_singles/control-roles.csv"]
    receipt = dict(dataset="wessels", n_pairs=len(idx), n_double_cells=int(support.to_numpy().sum()),
                   n_controls=int(cells.condition_role.eq("D_control").sum()), permitted_rna_rows=len(cells),
                   max_native_replay_error=checks,
                   inputs_sha256={str(p.relative_to(root)):sha256(p.read_bytes()).hexdigest() for p in inputs})
    output.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        np.savez_compressed(stage/"wessels.npz", **arrays)
        audit.to_csv(stage/"cell-audit.csv", index=False)
        depth_audit.to_csv(stage/"fixed-truth-audit.csv", index=False)
        qc.to_csv(stage/"assay-repeatability.csv", index=False, float_format="%.12g")
        receipt["output_sha256"] = {p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(stage.iterdir())}
        (stage/"measurement.json").write_text(json.dumps(receipt, indent=2)+"\n")
        for name in [*receipt["output_sha256"], "measurement.json"]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--wessels-geo", type=Path, default=GEO)
    args = parser.parse_args()
    measure_guides(args.root, args.output_dir or args.root / "results/guide_panel_inputs", args.wessels_geo)
