"""Replay the Norman cell-cycle and DNA-repair forecasts at single-program resolution."""
import argparse
from gzip import GzipFile
from hashlib import sha256
from io import TextIOWrapper
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..group_adaptation.hidden_group_roster import hidden_group_roster
from ..local_adaptation.adaptation_inputs import adaptation_inputs
from ..local_adaptation.assay_curve import assay_curve


def fit_cycle_adaptation(root, output):
    """Score each hidden program within the fixed group, then verify both assays against their earlier group errors."""
    results = root / "results"
    orders = results / "local_adaptation/sampling-orders.csv.gz"
    if not orders.is_file():
        raise FileNotFoundError("The frozen training draw register is required.")
    group_dir = results / "group_adaptation"
    group_scores = group_dir / "group-pair-errors.csv.gz"
    roster_path = group_dir / "group-roster.csv"
    roster = pd.read_csv(roster_path).set_index("panel_id", verify_integrity=True)
    group = "Cell cycle and DNA repair"
    programs = roster.index[roster.endpoint_group.eq(group)]
    if len(programs) != 7:
        raise ValueError("Expected the seven frozen hidden Norman cell-cycle and DNA-repair programs.")

    keys = ["outer_fold", "pair_id", "draw", "budget", "n_local"]
    models = ["adapted", "local", "addition", "frozen_source", "archived_local_ensemble"]
    records = []
    for block in pd.read_csv(group_scores, dtype={"budget": str}, chunksize=50000):
        records.append(block.loc[block.destination.eq("norman") & block.source.eq("wessels") &
                                 block.endpoint_group.eq(group), ["assay", *keys, *models]])
    earlier = pd.concat(records, ignore_index=True)
    filename = "program-pair-errors.csv.gz"
    columns = ["source", "destination", "assay", "endpoint_group", "panel_id", "n_programs", *keys, *models]
    output.mkdir(exist_ok=True, parents=True)
    checks = []
    with TemporaryDirectory(dir=output) as temp, threadpool_limits(limits=1):
        stage = Path(temp)
        with (stage / filename).open("wb") as raw, GzipFile(filename="", mode="wb", fileobj=raw,
                mtime=0, compresslevel=6) as compressed, TextIOWrapper(compressed) as writer:
            write_header = True
            for source, dest, assay, data, draws, x, truth, anchors, archived in adaptation_inputs(
                    root, destinations=("norman",)):
                pd.testing.assert_frame_equal(hidden_group_roster(data["hidden"]), roster)
                reference = earlier.loc[earlier.assay.eq(assay)].set_index(keys, verify_integrity=True)[models]
                reconstructed = np.zeros(reference.shape)
                for program in programs:
                    column = roster.index.get_loc(program)
                    selected = slice(column, column + 1)
                    table = assay_curve(x[:, :, selected], truth[:, :, selected], anchors[:, :, selected],
                                        archived[:, :, selected], data["pair_ids"], data["folds"], draws)
                    errors = table.set_index(keys, verify_integrity=True)[models]
                    if len(errors) != len(reference):
                        raise ValueError("The predictions do not cover every registered group evaluation.")
                    reconstructed += errors.loc[reference.index].to_numpy() / len(programs)
                    table = table.assign(source=source, destination=dest, assay=assay, endpoint_group=group,
                                         panel_id=program, n_programs=1)
                    table.to_csv(writer, index=False, header=write_header, columns=columns, float_format="%.12g",
                                 chunksize=10000)
                    write_header = False
                np.testing.assert_allclose(reconstructed, reference.to_numpy(), atol=1e-10, rtol=0)
                discrepancy = abs(reconstructed - reference.to_numpy()).max(axis=0)
                checks.append(dict(assay=assay, group_rows=len(reference),
                                   max_absolute_difference=dict(zip(models, discrepancy))))
        receipt = dict(source="wessels", destination="norman", programs=programs.tolist(),
                       group_rows=len(earlier), program_rows=len(earlier) * len(programs),
                       input_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in (orders, group_scores, roster_path)},
                       output_sha256=sha256((stage / filename).read_bytes()).hexdigest(), group_replay=checks)
        (stage / "fit-receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in (filename, "fit-receipt.json"):
            (stage / name).replace(output / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    fit_cycle_adaptation(args.root, args.output_dir or args.root / "results/cycle_adaptation")
