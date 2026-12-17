"""Compare Wessels gene selection on whole-target holdouts with the archived Norman result."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .plot_screen_selection import plot_screen_selection
from .selection_tables import selection_tables


def summarize_wessels_selection(root, error_path, output_dir):
    """Summarize both Wessels fits and place the two screen-level contrasts on one figure."""
    root, output_dir = Path(root), Path(output_dir)
    keys = ["target_a", "target_b", "development_fold"]
    with np.load(root / "results/family_inputs/wessels.npz", allow_pickle=False) as inputs:
        registered = pd.DataFrame(dict(zip(keys, [inputs["target_a"], inputs["target_b"], inputs["folds"]])))
        programs = inputs["anchor_ids"]
    with np.load(error_path, allow_pickle=False) as fit:
        np.testing.assert_array_equal(fit["programs"], programs)
        np.testing.assert_array_equal(fit["draws"], np.arange(1, 500))
        cases = pd.DataFrame({key: fit[key] for key in keys + ["held_target"]})
        distinct = cases[keys].drop_duplicates().sort_values(keys).reset_index(drop=True)
        pd.testing.assert_frame_equal(distinct, registered.sort_values(keys).reset_index(drop=True))
        tables = selection_tables(cases, programs, fit["draws"], fit["center_losses"], fit["variance_losses"])

    output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(output_dir / f"{name}.csv", index=False, float_format="%.12g")
    previous = root / "results/selection_review"
    norman = {key: pd.read_csv(previous / f"{key}.csv") for key in ["overall", "pair-scores", "program-scores"]}
    if set(norman["program-scores"].program) != set(programs):
        raise ValueError("Both screens must score the same 32 RNA programs.")
    comparison = []
    for screen, scores in [("Norman", norman), ("Wessels", tables)]:
        row = scores["overall"].set_index("weighting", verify_integrity=True).loc["pair"].to_dict()
        for unit in ["pair", "program"]:
            differences = scores[f"{unit}-scores"].variance_minus_center
            row[f"{unit}s_favor_variance"] = int((differences < 0).sum())
            row[f"{unit}s_favor_centers"] = int((differences > 0).sum())
        comparison.append(dict(screen=screen, **row))
    comparison = pd.DataFrame(comparison)
    count_columns = ["n_pairs", "n_targets", "n_programs", "n_draws", "draws_favor_center",
                     "draws_favor_variance", "draws_tied"]
    comparison[count_columns] = comparison[count_columns].astype(int)
    comparison.to_csv(output_dir / "screen-comparison.csv", index=False, float_format="%.12g")
    plot_screen_selection(comparison, output_dir / "figures")
    return comparison


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--error-path", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("results/wessels_selection_review"))
    args = parser.parse_args()
    summarize_wessels_selection(args.root, args.error_path, args.output_dir)
