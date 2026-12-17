from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .render_panel_review import render_panel_review


def write_panel_review(
    output_dir: Path,
    marker_review: pd.DataFrame,
    program_summary: pd.DataFrame,
    control_pools: pd.Series,
) -> dict[str, Path]:
    """Write the two CSV tables and their Markdown report after rendering the complete review."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {"markers": output_dir / "marker_coverage.csv",
             "programs": output_dir / "program_coverage.csv",
             "report": output_dir / "panel_review.md"}
    report = render_panel_review(marker_review, program_summary, control_pools)
    with TemporaryDirectory(dir=output_dir) as pending:
        draft = Path(pending)
        marker_review.to_csv(draft / paths["markers"].name, index=False)
        program_summary.to_csv(draft / paths["programs"].name, index=False)
        (draft / paths["report"].name).write_text(report, encoding="utf-8")
        for destination in paths.values():
            (draft / destination.name).replace(destination)
    return paths
