from pathlib import Path

import pandas as pd

from .measure_pair_partition import measure_pair_partition


def measure_locked_doubles(
    data_dir: Path, split_dir: Path, panel_path: Path, freeze_dir: Path, chunk_size: int = 500_000,
) -> tuple[dict[str, pd.DataFrame], dict]:
    """Verify the model freeze and measure locked-pair RNA against the frozen T control pool."""
    return measure_pair_partition(data_dir, split_dir, panel_path, "test", chunk_size, freeze_dir)
