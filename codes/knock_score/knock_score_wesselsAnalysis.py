import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .fit_graph_forecasts import fit_graph_forecasts
from .graph_errors import graph_errors
from .graph_random_maps import graph_random_maps
from .graph_relationships import graph_relationships
from .v1_release_files import v1_release_files
from .variance_predictions import variance_predictions
from .variance_summary import variance_summary
from .wessels_array_check import wessels_array_check
from .wessels_comparisons import wessels_comparisons
from .wessels_ensemble import wessels_ensemble
from .wessels_measurements import wessels_measurements

FREEZE_SHA256 = "a4030bc85e63e5379da60c699e5015c4332719555c61d0e26cbe60be4e6d467f"
CELL_CSV_SHA256 = "b4f23ea20b84474e05df98bbcb924ac46a5636370bf502fd184aabe37a2a709a"


def wessels_analysis(freeze: Path, extract: Path, output: Path):
    """Refit the specified methods under four measurement choices and save paired comparisons."""
    if output.resolve() == freeze.resolve():
        raise ValueError("Keep replication results separate from the frozen inputs.")
    if hashlib.sha256((freeze / "manifest.json").read_bytes()).hexdigest() != FREEZE_SHA256:
        raise ValueError("Unexpected Wessels freeze manifest.")
    with gzip.open(extract, "rb") as data:
        if hashlib.file_digest(data, "sha256").hexdigest() != CELL_CSV_SHA256:
            raise ValueError("The Wessels cell extract changed.")
    manifest = json.loads((freeze / "manifest.json").read_text())
    for name, sha in manifest["frozen"].items():
        if hashlib.sha256((freeze / name).read_bytes()).hexdigest() != sha:
            raise ValueError("A Wessels split or panel differs from the freeze.")
    panels = json.loads((freeze / "panels.json").read_text())
    pairs = pd.read_csv(freeze / "pairs.csv")
    cells = pd.read_csv(extract)
    if (cells.pool.value_counts().to_dict() != {"S":142, "D":141, "T":141, "single":2146, "double":26365}
            or cells.barcode.duplicated().any()):
        raise ValueError("Invalid THP-1 cell or control membership.")
    tables, scores, contrasts = {}, [], []
    tables["arrays"], tables["array-agreement"] = wessels_array_check(cells, panels)
    options = dict(programs=tuple(panels), n_pairs=len(pairs))
    for scenario in ["primary", "published", "omit_L1", "reference_T"]:
        a = wessels_measurements(cells, pairs, panels, scenario)
        ensemble = wessels_ensemble(a)
        e = ensemble["development_predictions"]
        v = variance_predictions(a, e, programs=tuple(panels))
        g = fit_graph_forecasts(a, e, include_parents=scenario == "primary", programs=tuple(panels),
                                fold_sizes=(28, 27, 27, 27, 27))
        errors, differences, losses = wessels_comparisons(e, g["predictions"], v["predictions"], scenario)
        scores.append(errors)
        contrasts.append(differences)
        if scenario != "primary":
            continue
        tables.update(ensemble=e, weights=ensemble["weights"], **{"ridge-fits": ensemble["ridge_fits"]})
        tables["all-pair-losses"] = losses
        tables.update(g)
        tables.update(graph_errors(g["predictions"], g["parent-holdouts"], **options))
        tables.update(graph_relationships(g["predictions"], **options))
        tables["random-maps"] = graph_random_maps(g["predictions"], programs=tuple(panels))
        random = errors.query("panel_id == 'overall' and model == 'random'").mae.item()
        gap = tables["relationships"].query("model == 'random'").absolute_gap.mean()
        if not np.allclose(tables["random-maps"][["standardized_mae", "mean_absolute_gap"]].mean(),
                           [random, gap], rtol=0, atol=1e-12):
            raise ValueError("Uniform neighbor reference disagrees with exhaustive enumeration.")
        summaries = variance_summary(v["predictions"], v["folds"])
        tables.update({"variance-" + name: x for name, x in {**v, **summaries}.items()})
    tables["metrics"] = pd.concat(scores, ignore_index=True)
    tables["comparisons"] = pd.concat(contrasts, ignore_index=True)
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for name, frame in tables.items():
            frame.to_csv(stage / (name + ".csv"), index=False, float_format="%.15g")
        receipt = {"freeze_sha256": hashlib.sha256((freeze / "manifest.json").read_bytes()).hexdigest(),
                   "extract_sha256": hashlib.sha256(extract.read_bytes()).hexdigest(),
                   "output_sha256": v1_release_files(stage), "rows": {k: len(v) for k, v in tables.items()},
                   "design": "Five grouped outer folds on 136 Wessels pairs. Separate 24 parent exclusions.",
                   "scenarios": "Endogenous with D, published totals, omit L1, T reference instead of D.",
                   "units": "Expression shifts in log2 units. MAE scaled by the RMS across 26 singles.",
                   "resampling": "300 cell resamples, ten single half splits, 10000 paired resamples of losses."}
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for path in stage.iterdir():
            path.replace(output / path.name)
    return output / "manifest.json"
