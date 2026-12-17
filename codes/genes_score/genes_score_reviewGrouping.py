"""Compare the registered whole-target predictions with two matched random panel controls."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from ..target_holdout_review.holdout_tables import holdout_tables


def review_grouping(root, model_dir, output_dir):
    """Verify the shared biological fit and compare error within each independently drawn control."""
    root, model_dir, output_dir = Path(root), Path(model_dir), Path(output_dir)
    previous = root / "results/target_holdout/held-errors.npz"
    case_labels = ["held_target", "target_a", "target_b", "development_fold"]
    summaries = {}
    with np.load(previous, allow_pickle=False) as old, np.load(model_dir / "grouping-errors.npz", allow_pickle=False) as new:
        for key in [*case_labels, "programs", "draws"]:
            np.testing.assert_array_equal(new[key], old[key], err_msg=key)
        np.testing.assert_array_equal(new["draws"], np.arange(500))
        cases = pd.DataFrame({key: new[key] for key in case_labels})
        programs = new["programs"]
        if cases.held_target.nunique() != 70 or len(cases) != 208 or len(set(programs)) != 32:
            raise ValueError("Expected 70 held targets, 208 forecast cases and 32 programs.")
        selected_losses, matched_losses = new["losses"], old["losses"]
        if selected_losses.shape != (500, 208, 32) or matched_losses.shape != selected_losses.shape:
            raise ValueError("Expected the original biological forecast and 499 controls on identical outcomes.")
        reference = abs(old["biological_prediction"] - old["truth"]) / old["scale"]
        np.testing.assert_allclose(matched_losses[0], reference, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(selected_losses[0], reference, rtol=1e-10, atol=1e-10)
        addition, ridge = old["addition_losses"], old["anchor_ridge_losses"]
        for control, losses in [("same_genes_shuffled", selected_losses), ("matched_random_genes", matched_losses)]:
            summaries[control] = holdout_tables(losses, cases, programs, addition, ridge)
    archived = pd.read_csv(root / "results/target_holdout_review/overall.csv").set_index("weighting")
    rebuilt = summaries["matched_random_genes"]["overall"].set_index("weighting").loc[archived.index, archived.columns]
    np.testing.assert_allclose(rebuilt, archived, rtol=1e-9, atol=1e-10)
    registry = pd.read_csv(root / "results/shared_panel_freeze/endpoints.csv").query("role == 'primary'")
    names = registry.set_index("program_id", verify_integrity=True).endpoint_label
    output_dir.mkdir(parents=True, exist_ok=True)
    for name in summaries["same_genes_shuffled"]:
        combined = pd.concat([tables[name].assign(control=control) for control, tables in summaries.items()],
                             ignore_index=True)
        combined.insert(0, "control", combined.pop("control"))
        if name == "program-scores":
            combined.insert(2, "endpoint_label", names.loc[combined.program].to_numpy())
        combined.to_csv(output_dir / (name + ".csv"), index=False, float_format="%.12g")
    return summaries["same_genes_shuffled"]["overall"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=Path.cwd(), type=Path)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    review_grouping(args.root, args.model_dir, args.output_dir or args.root / "results/grouping_review")
