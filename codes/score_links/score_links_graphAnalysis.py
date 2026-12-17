import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
import numpy as np
import pandas as pd

from .development_ridge_path import PENALTIES
from .fit_graph_forecasts import fit_graph_forecasts
from .graph_errors import graph_errors
from .graph_explorer import graph_explorer
from .graph_random_maps import graph_random_maps
from .graph_relationships import graph_relationships
from .graph_tuning_sensitivity import graph_tuning_sensitivity
from .plot_graph_cells import plot_graph_cells
from .plot_graph_networks import plot_graph_networks
from .plot_graph_selection import plot_graph_selection
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import v1_release_files
from .variance_inputs import REFERENCE_SHA256, variance_inputs


GRAPH_INPUTS = {
    "results/variance_measurements/manifest.json": "8ea9036ee49990380ff173446857da1f06176819a7bd3b2e17aaab74bf4c15e0",
    "results/variance_measurements/measurements.npz": "8dd815aed038876c3f16c0997bec415f55c8791dd493e5f91506b3f625984815",
    "results/v1_freeze/development-predictions.csv": REFERENCE_SHA256,
    "results/parent_training/predictions.csv": "1ae660a5ce7f9d089a2ca7cac1e218ffbbbbb6c28cb612b5c15c96b2f3d33473",
    "results/masking/program-relationships.csv": "f149decf08b06a48276989dd6bbf79718aa7236569ede0aa6d853d2dadfa3084",
    "data/program-panels/k562-review-v1/panels.json": "708cc4e0ca9a42891f8551cd4189fc377eb55e3998cd3d59060960ea27c4275c",
    "data/program-panels/k562-review-v1/graph-example-cells.csv.gz": "6ab915acc010909b995b3e35ea654d4ad368480e33c7737633e1870ba8c087b4",
}


def graph_analysis(root, output_dir):
    """Check the frozen cohort, refit graph and control models, and publish their comparisons."""
    root, output = Path(root), Path(output_dir)
    paths = {}
    for name, digest in GRAPH_INPUTS.items():
        path = root / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Frozen graph study input changed at {name}.")
        paths[path.name] = path
    if output.resolve() in {path.parent.resolve() for path in paths.values()}:
        raise ValueError("Choose a new output directory separate from all frozen inputs.")
    arrays, reference, _ = variance_inputs(root / "results")
    tables = fit_graph_forecasts(arrays, reference)
    primary = tables["predictions"]
    keys = ["target_a", "target_b", "development_fold", "panel_id"]
    check = primary.merge(pd.read_csv(paths["predictions.csv"])[keys + ["three", "twelve"]],
                          on=keys, validate="one_to_one")
    difference = np.abs(check[["own", "all"]].to_numpy() - check[["three", "twelve"]].to_numpy()).max()
    if len(check) != 416 or not difference < 1e-11:
        raise ValueError("The original three- and twelve-feature controls failed to replay.")
    tables.update(graph_errors(primary, tables["parent-holdouts"]))
    tables.update(graph_relationships(primary))
    maps = graph_random_maps(primary)
    tables["random-maps"] = maps
    tables["tuning-sensitivity"] = graph_tuning_sensitivity(arrays, primary, tables["neighbors"])
    random_loss = tables["errors"].query("scope=='development' and panel_id=='overall' and model=='random'")
    random_gap = tables["relationships"].query("model=='random'").absolute_gap.mean()
    if (len(maps) != 81 or not np.allclose([maps.standardized_mae.mean(), maps.mean_absolute_gap.mean()],
                                           [random_loss.standardized_mae.item(), random_gap], atol=1e-12, rtol=0)):
        raise ValueError("The independent enumeration disagrees with the random-neighbor reference.")
    panels = {p["id"]: p["markers"] for p in json.loads(paths["panels.json"].read_bytes())["panels"]
              if p["role"] == "primary"}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as scratch, mpl.rc_context(FIGURE_STYLE):
        stage = Path(scratch)
        for key, table in tables.items():
            table.to_csv(stage / f"{key}.csv", index=False, float_format="%.15g")
        figures = stage / "figures"
        figures.mkdir()
        singles = pd.read_csv(paths["program-relationships.csv"])
        (figures / "explore.html").write_text(graph_explorer(tables["relationships"], singles), encoding="utf-8")
        for name, draw, args in (
            ("networks", plot_graph_networks, (tables["relationships"],)),
            ("selection", plot_graph_selection, (tables["neighbors"], primary)),
            ("cells", plot_graph_cells, (pd.read_csv(paths["graph-example-cells.csv.gz"]), panels, primary)),
            ("masking-networks", plot_graph_networks, (singles, True)),
        ):
            fig = draw(*args)
            fig.savefig(figures / f"{name}.png", dpi=360, metadata={"Software": "CDSE"})
            fig.savefig(figures / f"{name}.svg", metadata={"Creator": "CDSE", "Date": None})
            fig.clear()
        manifest = {
            "input_sha256": GRAPH_INPUTS, "output_sha256": v1_release_files(stage),
            "rows": {k: len(t) for k, t in tables.items()},
            "cohort": "104 development pairs, 5 original folds, 4 programs. Separate 70 parent holdouts.",
            "graph": "Highest absolute training-double Spearman association, ties in primary program order.",
            "features": "Every selected program supplies sum, absolute difference and product of scaled singles.",
            "tuning": "Refit neighborhood within inner training splits. Minimize pooled validation MAE per output.",
            "penalties": PENALTIES, "baseline_max_log2_error": float(difference),
            "random": "Average errors over all 81 fixed one-neighbor maps, independently verified by enumeration.",
            "weighted": "Vote shares from 300 training-only cell resamples. Compare against equal weights.",
            "contrasts": "First minus second, 10,000 paired resamples of 104 pairs, fixed forecasts, seed 4548.",
            "tuning_sensitivity": "Post hoc check of fixed penalties and separate pre-tuning of candidates.",
            "illustrations": "Only plots use the cell extract and masking table. DUSP9 + SNAI1 is a development pair.",
            "versions": {"numpy": np.__version__, "pandas": pd.__version__, "matplotlib": mpl.__version__},
        }
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*manifest["output_sha256"], "manifest.json"]:
            (output / name).parent.mkdir(exist_ok=True)
            (stage / name).replace(output / name)
    return output / "manifest.json"
