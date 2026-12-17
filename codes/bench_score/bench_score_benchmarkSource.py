from pathlib import Path

import pandas as pd


def benchmark_source(cache: Path):
    """Compare the two journal panels and return their common pair-level score records."""
    panels = []
    for n in [3, 6]:
        path = cache / f"41592_2025_2772_MOESM{n}_ESM.xlsx"
        frame = pd.read_excel(path, sheet_name="Panel A", engine="openpyxl")
        if not frame.dataset_name.eq("norman_from_scfoundation").all() or len(frame) != 2790:
            raise ValueError("Unexpected journal cohort.")
        panels.append(frame[["seed", "method", "perturbation", "train", "l2", "r2_delta"]])
    pd.testing.assert_frame_equal(*panels, check_exact=True)
    return panels[0].rename(columns={"r2_delta": "pearson_delta"})
