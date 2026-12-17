import numpy as np
import pandas as pd


def validate_anchors(root, predictions, dataset):
    """Check native outcomes and baselines against released measurements from the earlier 32-program experiments."""
    keys = ["pair_id", "panel_id", "development_fold"]
    base = predictions.loc[predictions.family.eq("anchor_only")].copy()
    base["pair_id"] = base.target_a + "+" + base.target_b
    base = base.set_index(keys, verify_integrity=True).sort_index()
    if dataset == "norman":
        path = root / "results/program_ablation/oof-predictions.csv"
        old = pd.read_csv(path).query("role == 'primary'").rename(columns={"program_id": "panel_id"})
        mapping = {"addition": "addition", "sum": "calibrated_sum", "sum_difference_product": "ridge"}
        for name, model in mapping.items():
            model_rows = old.loc[old.model.eq(name)].set_index(keys, verify_integrity=True).sort_index()
            if not model_rows.index.equals(base.index):
                raise ValueError("Norman anchor and fold labels do not match the published ablation.")
            np.testing.assert_allclose(base[model] / base.scale, model_rows.predicted, atol=2e-5, rtol=2e-5)
        np.testing.assert_allclose(base.observed / base.scale, model_rows.observed, atol=2e-5, rtol=2e-5)
        np.testing.assert_allclose(base.scale, model_rows.scale, atol=2e-6, rtol=2e-5)
    else:
        path = root / "results/knockdown_replication/full-residuals.csv.gz"
        old = pd.read_csv(path).rename(columns={"program_id": "panel_id"}).set_index(keys, verify_integrity=True).sort_index()
        if not old.index.equals(base.index):
            raise ValueError("Wessels anchor and fold labels do not match the published knockdown evaluation.")
        np.testing.assert_allclose(base.observed, old.observed_log, atol=2e-5, rtol=2e-5)
        # The earlier two-scale study put a zero floor on extrapolated marker CPM.
        # The core forecasting model adds log shifts directly; only uncensored marker sets coincide.
        untouched = old.negative_log_markers.eq(0)
        np.testing.assert_allclose(base.addition[untouched], old.log_null_log[untouched], atol=2e-5, rtol=2e-5)
        if (base.addition[~untouched] > old.log_null_log[~untouched] + 2e-5).any():
            raise ValueError("Clipping an extrapolated RNA level can only increase the earlier baseline.")
        np.testing.assert_allclose(base.scale, old.log_scale, atol=2e-6, rtol=2e-5)
