import pandas as pd


def panel_response_table(shifts: pd.DataFrame, sampling: pd.DataFrame, panels: list[dict]) -> pd.DataFrame:
    """Average the marker shifts for each scored panel and attach target sample sizes."""
    tables = []
    for panel in panels:
        members = panel["markers"]
        tables.append(sampling.assign(
            panel_id=panel["id"], role=panel["role"], n_markers=len(members),
            score=shifts[members].mean(axis=1),
        ).reset_index())
    columns = ["target", "panel_id", "role", "n_markers", "n_cells", "library_umis", "score"]
    return pd.concat(tables, ignore_index=True)[columns]
