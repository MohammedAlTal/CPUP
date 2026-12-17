import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import pandas as pd

from .marker_program_correlations import marker_program_correlations
from .plot_marker_program_context import plot_marker_program_context
from .response_figure_style import FIGURE_STYLE


def write_descriptive_panel_views(measurement_dir: Path, panel_path: Path, output_dir: Path) -> dict[str, Path]:
    """Write the signed marker correlations and a separate annotated plot for each descriptive set."""
    measurement_dir, output_dir = Path(measurement_dir), Path(output_dir)
    panels = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    primary_ids = [panel["id"] for panel in panels["panels"] if panel["role"] == "primary"]
    correlations = marker_program_correlations(
        pd.read_csv(measurement_dir / "responses.csv"), pd.read_csv(measurement_dir / "marker-effects.csv"), panels,
    )
    (output_dir / "figures").mkdir(parents=True, exist_ok=True)
    names = ["marker-to-program.csv"]
    with TemporaryDirectory(dir=output_dir) as pending, matplotlib.rc_context(FIGURE_STYLE):
        staging = Path(pending)
        (staging / "figures").mkdir()
        correlations.to_csv(staging / names[0], index=False, float_format="%.15g", lineterminator="\n")
        for panel in panels["panels"]:
            if panel["role"] != "descriptive":
                continue
            figure = plot_marker_program_context(correlations, panel, primary_ids)
            for ext in ("png", "svg"):
                name = f"figures/{panel['id'].replace('_', '-')}.{ext}"
                metadata = {"Software": "CDSE"} if ext == "png" else {"Creator": "CDSE", "Date": None}
                figure.savefig(staging / name, dpi=180, metadata=metadata)
                names.append(name)
            figure.clear()
        for name in names:
            (staging / name).replace(output_dir / name)
    return {name: output_dir / name for name in names}
