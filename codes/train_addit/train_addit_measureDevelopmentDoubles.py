from pathlib import Path

import pandas as pd

from .measure_pair_partition import measure_pair_partition


def measure_development_doubles(
    data_dir: Path, split_dir: Path, panel_path: Path, chunk_size: int = 500_000,
) -> tuple[dict[str, pd.DataFrame], dict]:
    """Allowlist development pairs and D controls and measure their four primary RNA readouts."""
    return measure_pair_partition(data_dir, split_dir, panel_path, "development", chunk_size)
