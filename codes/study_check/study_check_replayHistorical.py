import hashlib
import json

import matplotlib as mpl
import numpy as np
import pandas as pd

from ..ensemble_paired_comparisons import ensemble_paired_comparisons
from ..plot_publication_pair_forecasts import plot_publication_pair_forecasts


def replay_historical(root, output):
    """Reaggregate the 27 historical pair errors and redraw the forecast figure."""
    source = root / "results/v1_test"
    receipt = json.loads((source / "manifest.json").read_text())
    for name in ["model-metrics.csv", "pair-errors.csv", "paired-comparisons.csv"]:
        if hashlib.sha256((source / name).read_bytes()).hexdigest() != receipt["sha256"][name]:
            raise ValueError(f"File differs from the original scored release: {name}")
    pair_errors = pd.read_csv(source / "pair-errors.csv")
    metrics = pd.read_csv(source / "model-metrics.csv").query("panel_id == 'all_primary'")
    means = pair_errors.groupby("model").standardized_mae.mean()
    np.testing.assert_allclose(means[metrics.model], metrics.standardized_mae, atol=1e-14, rtol=1e-13)
    comparisons, _ = ensemble_paired_comparisons(pair_errors)
    pd.testing.assert_frame_equal(comparisons, pd.read_csv(source / "paired-comparisons.csv"),
                                  rtol=1e-10, atol=1e-12)
    style = {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none",
             "svg.hashsalt": "cdse-publication-figures", "savefig.facecolor": "white"}
    with mpl.rc_context(style):
        figure = plot_publication_pair_forecasts(root)
        figure.savefig(output / "pair-forecasts.png", dpi=400, metadata={"Software": "CDSE"})
        figure.clear()
    gain = comparisons.query("model == 'repeatability_blend' and comparator == 'program_blend'").iloc[0]
    return {"source": "Archived pair errors from the original scored release",
            "pairs": int(metrics.n_pairs.iloc[0]), "programs": int(metrics.n_programs.iloc[0]),
            "model_mae": means.to_dict(), "penalty_gain": float(gain.mean_standardized_advantage),
            "penalty_interval": [float(gain.bootstrap_p025), float(gain.bootstrap_p975)]}
