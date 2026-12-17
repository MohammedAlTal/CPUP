from pathlib import Path

import matplotlib
import pandas as pd

from .plot_marker_coverage import plot_marker_coverage
from .plot_marker_influence import plot_marker_influence
from .plot_panel_membership import plot_panel_membership
from .plot_single_response_heatmap import plot_single_response_heatmap
from .plot_split_half_repeatability import plot_split_half_repeatability
from .response_figure_style import FIGURE_STYLE


def render_single_response_figures(
    tables: dict[str, pd.DataFrame], panels: dict, evidence: pd.DataFrame, output_dir: Path,
) -> list[Path]:
    """Render the five measurement figures as high-resolution PNG and editable SVG files."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    with matplotlib.rc_context(FIGURE_STYLE):
        figures = {
            "panel-membership": plot_panel_membership(panels),
            "marker-coverage": plot_marker_coverage(panels, evidence),
            "single-responses": plot_single_response_heatmap(tables["responses"], panels),
            "split-half-repeatability": plot_split_half_repeatability(tables, panels),
            "marker-influence": plot_marker_influence(tables, panels),
        }
        for name, figure in figures.items():
            for suffix in ("png", "svg"):
                path = output_dir / f"{name}.{suffix}"
                metadata = {"Software": "CDSE"} if suffix == "png" else {"Creator": "CDSE", "Date": None}
                figure.savefig(path, dpi=180, metadata=metadata)
                paths.append(path)
            figure.clear()
    return paths
