"""Measure Norman historical outcomes once, after validating both frozen prediction releases."""

import argparse
import fcntl
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import h5py
import numpy as np
import pandas as pd

from .condition_shifts import condition_shifts
from .historical_cells import historical_cells
from .project_scores import project_scores
from .selected_gene_matrix import selected_gene_matrix


def release_historical(root, geo, freeze_commit, fit_digest):
    """Verify fitted models and panel definitions, then atomically release measured historical outcomes."""
    out = root / "results/family_historical"
    destination = out / "norman-historical.npz"
    inputs = root / "results/family_inputs"
    models = root / "results/family_models"
    fit = models / "norman-fit-receipt.json"
    with fit.open("rb") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        metadata = handle.read()
        if sha256(metadata).hexdigest() != fit_digest:
            raise ValueError("Norman fit receipt differs from the expected pre-outcome digest.")
        frozen = json.loads(metadata)
        for path in (fit, inputs / "norman-memberships.csv", inputs / "norman.npz",
                     models / "norman-frozen-common.csv.gz", models / "norman-frozen-own.csv.gz"):
            version = subprocess.check_output(["git", "-C", str(root), "show",
                                               freeze_commit + ":" + path.relative_to(root).as_posix()])
            if version != path.read_bytes():
                raise ValueError(f"The historical read requires the frozen version of {path.name}.")
        for name, digest in frozen["output_sha256"].items():
            if sha256((models / name).read_bytes()).hexdigest() != digest:
                raise ValueError(f"Model product {name} differs from the pre-outcome fit receipt.")
        if sha256((inputs / "norman.npz").read_bytes()).hexdigest() != frozen["input_sha256"]:
            raise ValueError("Raw scoring inputs differ from the pre-outcome model training archive.")
        if out.exists():
            saved = json.loads((out / "measurement.json").read_text())
            if (saved["fit_receipt_sha256"] != fit_digest or saved["freeze_commit"] != freeze_commit
                    or sha256(destination.read_bytes()).hexdigest() != saved["outcome_sha256"]):
                raise ValueError("A previous historical measurement differs from the requested freeze.")
            print("Existing historical release verified without rereading raw RNA.")
            return
        register = pd.read_csv(inputs / "norman-memberships.csv")
        genes = np.sort(register.stable_gene_id.unique())
        with np.load(inputs / "norman.npz", allow_pickle=False) as training:
            ids = {key: training[key] for key in ("panel_ids", "anchor_ids")}
            a, b = training["test_target_a"], training["test_target_b"]
        pair_ids = pd.Index([left + "+" + right for left, right in zip(a, b)])
        split_dir = root / "results/pair_split"
        split = json.loads((split_dir / "manifest.json").read_text())
        pairs = pd.read_csv(split_dir / "pairs.csv").query("split == 'test'")
        pairs = pairs.set_index(pairs.target_a + "+" + pairs.target_b).loc[pair_ids]
        with h5py.File(root / "data/h5ad/norman_2019_raw.h5ad", "r", rdcc_nbytes=67108864) as h5:
            cells = historical_cells(h5, geo, split, pairs)
            axis = pd.DataFrame({"feature_id": np.char.decode(h5["var"]["index"].astype("S"), "utf-8"),
                                 "gene": h5["uns/gene_symbols_categories"].asstr()[:][h5["var"]["gene_symbols"]]})
            cells, counts = selected_gene_matrix(h5["X"], cells, axis, genes)
        labels, shifts = condition_shifts(cells, counts, np.ones(len(cells), dtype=bool), "test", "T_control")
        shifts = shifts[labels.get_indexer(pair_ids)]
        observed = {f"test_{key}": project_scores(shifts, genes, register.loc[register.role.eq(role)], ids[key + "_ids"])
                    for key, role in (("anchor", "anchor"), ("panel", "family"))}
        v1 = pd.read_csv(root / "results/v1_test_measurements/test-labels.csv")
        v1.index = v1.target_a + "+" + v1.target_b
        for anchor in ("g1s_replication", "glycolytic_enzymes"):
            expected = v1.loc[v1.panel_id.eq(anchor), "observed_shift"].loc[pair_ids]
            actual = observed["test_anchor"][:, pd.Index(ids["anchor_ids"]).get_loc(anchor)]
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-10)
        with TemporaryDirectory(dir=out.parent) as scratch:
            stage = Path(scratch) / "release"
            stage.mkdir()
            np.savez_compressed(stage / destination.name, **ids, target_a=a, target_b=b, **observed)
            receipt = {"freeze_commit": freeze_commit, "fit_receipt_sha256": fit_digest,
                       "outcome_sha256": sha256((stage / destination.name).read_bytes()).hexdigest(),
                       "controls": split["control_pools"]["T"], "historical_pairs": len(pairs),
                       "double_cells": int(pairs.n_cells.sum()), "shared_anchors": len(ids["anchor_ids"]),
                       "family_endpoints": len(ids["panel_ids"]), "prior_v1_anchor_measurements_verified": 54}
            (stage / "measurement.json").write_text(json.dumps(receipt, indent=2) + "\n")
            stage.rename(out)
        print(f"Released {destination} against pre-outcome commit {freeze_commit}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--geo-dir", type=Path, default=Path.home() / "Library/Caches/cdse/GSE133344")
    parser.add_argument("--freeze-commit", required=True)
    parser.add_argument("--fit-digest", required=True)
    args = parser.parse_args()
    release_historical(args.root.resolve(), args.geo_dir, args.freeze_commit, args.fit_digest)
