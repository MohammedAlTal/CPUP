import pandas as pd

from .pair_measurement_tables import pair_measurement_tables


def development_measurement_tables(lanes: pd.DataFrame, pairs: pd.DataFrame, panels: list[dict]) -> dict[str, pd.DataFrame]:
    """Normalize development marker sums against D controls using each pair's lane library weights."""
    return pair_measurement_tables(lanes, pairs, panels, "development")
