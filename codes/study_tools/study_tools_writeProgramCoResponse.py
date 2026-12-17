import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
import pandas as pd

from .plot_program_co_response import plot_program_co_response
from .program_co_response_tables import program_co_response_tables
from .response_figure_style import FIGURE_STYLE


def write_program_co_response(measurement_dir: Path, panel_path: Path, output_dir: Path) -> dict[str, Path]:
    """Read the measured single responses and publish their edge values and one plot per scored program."""
    measurement_dir, output_dir = Path(measurement_dir), Path(output_dir)
    panels = json.loads(Path(panel_path).read_bytes())
    responses = pd.read_csv(measurement_dir / "responses.csv")
    correlations = program_co_response_tables(responses, panels)
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        stage = Path(temporary)
        (stage / "figures").mkdir()
        correlations.to_csv(stage / "program-correlations.csv", index=False, float_format="%.15g", lineterminator="\n")
        with matplotlib.rc_context(FIGURE_STYLE):
            for panel in panels["panels"]:
                if panel["role"] not in {"primary", "exploratory"}:
                    continue
                figure = plot_program_co_response(correlations, panels, panel["id"])
                stem = panel["id"].replace("_", "-")
                figure.savefig(stage / "figures" / f"{stem}.png", dpi=180, metadata={"Software": "CDSE"})
                figure.savefig(stage / "figures" / f"{stem}.svg", metadata={"Creator": "CDSE", "Date": None})
                figure.clear()
        paths = [p.relative_to(stage) for p in sorted(stage.rglob("*")) if p.is_file()]
        (output_dir / "figures").mkdir(exist_ok=True)
        for rel in paths:
            (stage / rel).replace(output_dir / rel)
    return {rel.as_posix(): output_dir / rel for rel in paths}
