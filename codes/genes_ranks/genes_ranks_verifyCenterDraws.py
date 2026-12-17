import numpy as np
import pandas as pd


def verify_center_draws(root, center_losses, held_targets, draws):
    """Compare both archived error summaries for every shuffled center-pool draw."""
    archive = pd.read_csv(root / "results/grouping_review/draw-scores.csv")
    archived = archive.loc[archive.control.eq("same_genes_shuffled") & archive.draw.gt(0)].sort_values("draw")
    np.testing.assert_array_equal(archived.draw, draws)
    context_mae = center_losses.mean(axis=2)
    pair_mae = context_mae.mean(axis=1)
    target_mae = np.mean([context_mae[:, held_targets == target].mean(axis=1)
                          for target in np.unique(held_targets)], axis=0)
    replay = np.column_stack([pair_mae, target_mae])
    expected = archived[["pair_balanced_mae", "target_balanced_mae"]].to_numpy()
    # The saved scores use 12 significant digits.
    np.testing.assert_allclose(replay, expected, rtol=0, atol=1e-11)
    return float(np.abs(replay - expected).max())
