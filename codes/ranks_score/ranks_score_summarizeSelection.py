"""Summarize gene-selection performance on the Norman whole-target development splits."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from .plot_selection import plot_selection
from .selection_tables import selection_tables


def summarize_selection(error_path, output_dir):
    """Read the two selection fits, summarize their paired errors, and draw the comparison."""
    output_dir = Path(output_dir)
    with np.load(error_path, allow_pickle=False) as data:
        cases = pd.DataFrame({key: data[key] for key in ["held_target", "target_a", "target_b", "development_fold"]})
        programs, draws = data["programs"], data["draws"]
        if len(cases) != 208 or cases.held_target.nunique() != 70 or len(programs) != 32:
            raise ValueError("Expected all 208 Norman whole-target forecasts across 32 programs.")
        np.testing.assert_array_equal(draws, np.arange(1, 500))
        tables = selection_tables(cases, programs, draws, data["center_losses"], data["variance_losses"])
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(output_dir / (name + ".csv"), index=False, float_format="%.12g")
    plot_selection(tables["overall"], tables["pair-scores"], output_dir / "figures")
    return tables["overall"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--error-path", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("results/selection_review"))
    args = parser.parse_args()
    summarize_selection(args.error_path, args.output_dir)
