"""Review whole-target ridge errors for Norman development pairs."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .holdout_tables import holdout_tables
from .matched_score import matched_score


def review_target_holdout(root, model_dir, output_dir):
    """Validate the pair and program axes, then write paired control comparisons and target sensitivities."""
    root, model_dir, output_dir = Path(root), Path(model_dir), Path(output_dir)
    pair_cols = ["target_a", "target_b", "development_fold"]
    with np.load(root / "results/family_inputs/norman.npz", allow_pickle=False) as reference:
        frozen_pairs = pd.DataFrame(dict(zip(pair_cols, [reference["target_a"], reference["target_b"], reference["folds"]])))
        programs = reference["anchor_ids"]
    with np.load(model_dir / "held-errors.npz", allow_pickle=False) as archive:
        np.testing.assert_array_equal(archive["draws"], np.arange(500))
        np.testing.assert_array_equal(archive["programs"], programs)
        cases = pd.DataFrame({key: archive[key] for key in pair_cols + ["held_target"]})
        if len(cases) != 208 or cases.held_target.nunique() != 70 or len(programs) != 32 or len(frozen_pairs) != 104:
            raise ValueError("Expected 208 predictions on 104 Norman pairs, 70 target holdouts and 32 RNA programs.")
        actual = cases[pair_cols].drop_duplicates().sort_values(pair_cols, ignore_index=True)
        pd.testing.assert_frame_equal(actual, frozen_pairs.sort_values(pair_cols, ignore_index=True), check_dtype=False)
        tables = holdout_tables(archive["losses"], cases, programs, archive["addition_losses"], archive["anchor_ridge_losses"])
        bridge_cases = pd.DataFrame({key: archive["bridge_" + key] for key in pair_cols})
        pd.testing.assert_frame_equal(bridge_cases.sort_values(pair_cols, ignore_index=True),
                                      frozen_pairs.sort_values(pair_cols, ignore_index=True), check_dtype=False)
        bridge_loss = archive["bridge_losses"]
        addition, anchor = archive["bridge_addition_losses"], archive["bridge_anchor_ridge_losses"]
        if (bridge_loss.shape != (500, len(frozen_pairs), len(programs)) or addition.shape != bridge_loss.shape[1:]
                or anchor.shape != addition.shape or not np.isfinite(bridge_loss).all()
                or not np.isfinite(addition).all() or not np.isfinite(anchor).all()
                or (bridge_loss < 0).any() or (addition < 0).any() or (anchor < 0).any()):
            raise ValueError("Expected finite matched errors and baselines for all 104 pair-holdout bridge cases.")
        bridge_means = bridge_loss.mean(axis=(1, 2))
        tables["draw-scores"]["pair_holdout_bridge_mae"] = bridge_means
        tables["bridge"] = pd.DataFrame([dict(weighting="pair", **matched_score(bridge_means),
                                              addition_mae=addition.mean(), anchor_ridge_mae=anchor.mean(),
                                              n_pairs=len(frozen_pairs), n_programs=len(programs))])
    registry = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv").query("role == 'primary'")
    labels = registry.set_index("program_id", verify_integrity=True).endpoint_label
    program_scores = tables["program-scores"]
    program_scores.insert(1, "endpoint_label", labels.loc[program_scores.program].to_numpy())
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(output_dir / (name + ".csv"), index=False, float_format="%.12g")
    return tables["overall"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path.cwd(), type=Path)
    parser.add_argument("--model-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_target_holdout(args.root, args.model_dir or args.root / "results/target_holdout",
                          args.output_dir or args.root / "results/target_holdout_review")
