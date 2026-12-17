"""Replay local adaptation and score each pair within six hidden RNA program groups."""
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

from ..local_adaptation.adaptation_inputs import adaptation_inputs
from ..local_adaptation.assay_curve import assay_curve
from ..rotation_visuals.panel_labels import GROUPS
from .hidden_group_roster import hidden_group_roster


def fit_group_adaptation(root, output):
    """Compute group-wise pair MAEs using the registered local draws and verify the pooled replay."""
    previous = root / "results/local_adaptation"
    orders = previous / "sampling-orders.csv.gz"
    if not orders.is_file():
        raise FileNotFoundError("The original calibration draw register is required.")
    pair_reference = previous / "pair-errors.csv.gz"
    pool = pd.read_csv(pair_reference, dtype={"budget": str})
    group_reference = root / "results/screen_transfer_review/group-transfer.csv"
    reference = pd.read_csv(group_reference).query("scaling == 'screen_singles' and model == 'ensemble'")
    ref_index = ["source", "destination", "assay", "endpoint_group"]
    reference = reference.set_index(ref_index, verify_integrity=True)
    keys = ["outer_fold", "pair_id", "draw", "budget", "n_local"]
    models = ["adapted", "local", "addition", "frozen_source", "archived_local_ensemble"]
    columns = [*ref_index, "n_programs", *keys, *models]

    output.mkdir(exist_ok=True, parents=True)
    records = []
    expected_roster = None
    filename = "group-pair-errors.csv.gz"
    with TemporaryDirectory(dir=output) as tmp, threadpool_limits(limits=1):
        stage = Path(tmp)
        with (stage/filename).open("wb") as raw, GzipFile(filename="", mode="wb", fileobj=raw,
                                                          mtime=0, compresslevel=6) as gz, TextIOWrapper(gz) as writer:
            first = True
            for source, destination, assay, data, sampled, x, truth, anchors, archived in adaptation_inputs(root):
                roster = hidden_group_roster(data["hidden"])
                if expected_roster is None:
                    expected_roster = roster
                else:
                    pd.testing.assert_frame_equal(expected_roster, roster)
                keep = pool.source.eq(source) & pool.destination.eq(destination) & pool.assay.eq(assay)
                pooled = pool.loc[keep].set_index(keys, verify_integrity=True)[models]
                reconstructed = np.zeros(pooled.shape)
                for group in GROUPS:
                    mask = roster.endpoint_group.eq(group).to_numpy()
                    n_programs = int(mask.sum())
                    table = assay_curve(x[:, :, mask], truth[:, :, mask], anchors[:, :, mask], archived[:, :, mask],
                                        data["pair_ids"], data["folds"], sampled)
                    errors = table.set_index(keys, verify_integrity=True).loc[pooled.index, models]
                    if len(errors) != len(table):
                        raise ValueError("Group scores and archived scores cover different evaluation pairs or draws.")
                    reconstructed += n_programs * errors.to_numpy() / len(roster)

                    # The zero-budget baselines can also be recovered from the earlier group transfer analysis.
                    zero = table.loc[table.budget.eq("0") & table.draw.eq(0)]
                    expected = reference.loc[(source, destination, assay, group)]
                    np.testing.assert_allclose(zero[["adapted", "addition", "archived_local_ensemble"]].mean(),
                                               expected[["transfer_measured_mae", "addition_mae", "local_measured_mae"]].to_numpy(dtype=float),
                                               atol=1e-10, rtol=0)
                    table = table.assign(source=source, destination=destination, assay=assay,
                                         endpoint_group=group, n_programs=n_programs)
                    table.to_csv(writer, columns=columns, index=False, header=first, float_format="%.12g",
                                 chunksize=10000)
                    first = False
                max_error = np.max(np.abs(reconstructed - pooled.to_numpy()), axis=0)
                np.testing.assert_allclose(reconstructed, pooled, atol=1e-10, rtol=0)
                records.append(dict(source=source, destination=destination, assay=assay, pair_rows=len(pooled),
                                    max_absolute_difference=dict(zip(models, max_error))))
        expected_roster.to_csv(stage / "group-roster.csv")
        receipt = dict(pooled_pair_rows=sum(r["pair_rows"] for r in records), group_rows=len(GROUPS) * len(pool),
                       reference_sha256={p.name: sha256(p.read_bytes()).hexdigest()
                                         for p in [orders, pair_reference, group_reference]},
                       output_sha256=sha256((stage/filename).read_bytes()).hexdigest(), pooled_replay=records)
        (stage/"fit-receipt.json").write_text(json.dumps(receipt, indent=2)+"\n")
        for name in [filename, "group-roster.csv", "fit-receipt.json"]:
            (stage/name).replace(output/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    fit_group_adaptation(args.root, args.output_dir or args.root / "results/group_adaptation")
