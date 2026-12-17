"""Measure and compare program associations across the Norman development experiments."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .crossed_edges import crossed_edges
from .network_view import network_view

READOUTS = ["log_on_log_residual", "linear_on_log_residual", "log_on_cpm_residual", "linear_on_cpm_residual"]


def main():
    """Calculate crossed measured associations, shared forecast errors and reproduced forecast links."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--half-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    results = args.root / "results"
    reference = args.half_dir or results / "program_repeatability"
    output = args.output_dir or results / "program_repeatability/networks"
    half_receipt = json.loads((reference / "half-manifest.json").read_bytes())
    files = {reference / "half-residuals.csv.gz": half_receipt["output_sha256"]["half-residuals.csv.gz"],
             results / "program_ablation/oof-predictions.csv": "a28a6bd7054c71c523633befb953f874c37522e6a3b86e52bf24bf88f0dfd224",
             results / "program_nonlinear/oof-predictions.csv": "ae1e0f284fea536c7d46d7edc7450d40aef1a0f37c3fafcbc2f18dd74e3421b1",
             results / "program_errors/robustness/half-scores.csv": "7d00498fa5ddffa60956915aa836f73083101b7fed65c6fd1bbbf12a8090e3ea",
             results / "shared_panel_freeze/markers.csv": "6f0f30e3410e425e2c5760f956dd90d4c6e898aec0f5f37abd9f58ce030aa030",
             results / "shared_panel_freeze/endpoints.csv": "a66a1c7951c3d59750577ba81f14eee91752ce6982f98adb14f2c79f151b6d5b"}
    for path, digest in files.items():
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected Norman release input {path.name}.")
    half = pd.read_csv(reference / "half-residuals.csv.gz", float_precision="round_trip")
    programs = pd.Index(sorted(pd.read_csv(results / "shared_panel_freeze/endpoints.csv")
                               .query("role == 'primary'").program_id))
    pairs = pd.Index(sorted(half.pair_id.unique()))
    if len(pairs) != 104 or len(programs) != 32 or set(half.seed) != set(range(4480, 4490)):
        raise ValueError("Unexpected number of pairs, programs or cell splits.")
    markers = pd.read_csv(results / "shared_panel_freeze/markers.csv").groupby("program_id").stable_gene_id.agg(set)
    crossed = []
    for seed, sample in half.groupby("seed"):
        sides = sample.pivot(index="pair_id", columns=["half", "program_id"], values=READOUTS)
        for readout in READOUTS:
            edges = crossed_edges(sides[readout]["A"], sides[readout]["B"], pairs, programs)
            crossed.append(edges.assign(seed=seed, readout=readout))
    evidence = pd.concat(crossed, ignore_index=True)
    keys = ["program_a", "program_b"]
    evidence["min_rho"] = evidence[["rho_ab", "rho_ba"]].min(axis=1, skipna=False)
    evidence["max_rho"] = evidence[["rho_ab", "rho_ba"]].max(axis=1, skipna=False)
    per_seed = evidence.groupby(["seed", *keys]).agg(
        low=("min_rho", "min"), high=("max_rho", "max"), n=("min_rho", "count"))
    per_seed["code"] = np.select([(per_seed.low >= .35) & per_seed.n.eq(4),
                                  (per_seed.high <= -.35) & per_seed.n.eq(4)], [1, -1], default=0)
    reference_seed = per_seed.loc[4480]
    codes = per_seed.code.unstack("seed")
    recurrence = codes.eq(codes[4480], axis=0).sum(axis=1).where(codes[4480].ne(0), 0)
    first = evidence.query("seed == 4480").set_index([*keys, "readout"])
    log = first.xs(READOUTS[0], level="readout").sort_index().copy()
    log["shared_markers"] = [len(markers[a] & markers[b]) for a, b in log.index]
    log["n_repeated_splits"] = recurrence
    weakest = np.maximum(reference_seed.low, -reference_seed.high).clip(lower=0)
    views = [network_view(log, "split_cells", "all_scales", recurrence >= 8, reference_seed.code, weakest)]

    for readout, name in zip(READOUTS[:2], ["log_addition", "linear_addition"]):
        observed = first.xs(readout, level="readout").sort_index().copy()
        observed["shared_markers"] = log.shared_markers
        signs = np.sign(observed.rho_ab)
        weights = observed[["rho_ab", "rho_ba"]].abs().min(axis=1, skipna=False)
        views.append(network_view(observed, "addition_scales", name,
                                  signs == np.sign(observed.rho_ba), signs, weights))
    measured = views[1]
    previous = pd.read_csv(results / "program_errors/robustness/half-scores.csv").query("role == 'primary'")
    errors = crossed_edges(*[previous.pivot(index="pair_id", columns="program_id", values=col)
                             for col in ["miss_A", "miss_B"]], pairs, programs).set_index(keys)
    errors["shared_markers"] = log.shared_markers
    signs = np.sign(errors.rho_ab)
    views.append(network_view(errors, "direction_errors", "calibrated_errors", signs == np.sign(errors.rho_ba),
                              signs, errors[["rho_ab", "rho_ba"]].abs().min(axis=1, skipna=False)))

    ablation = pd.read_csv(results / "program_ablation/oof-predictions.csv", float_precision="round_trip").query("role == 'primary'")
    nonlinear = pd.read_csv(results / "program_nonlinear/oof-predictions.csv", float_precision="round_trip").query("role == 'primary'")
    table = ablation.pivot(index=["pair_id", "program_id"], columns="model", values="predicted")
    total = table.addition
    calibrated = (table["sum"] - total).unstack()
    tree = (nonlinear.set_index(["pair_id", "program_id"]).nonlinear - total).unstack()
    for experiment, model, shifts in [("feature_ablation", "calibrated", calibrated),
                                       ("feature_ablation", "full_ridge", (table.sum_difference_product - total).unstack()),
                                       ("shallow_tree", "calibrated", calibrated), ("shallow_tree", "tree", tree)]:
        fitted = crossed_edges(shifts, shifts, pairs, programs).set_index(keys)
        overlay = measured.copy()
        overlay["prediction_rho"] = fitted.rho_ab
        signs = np.sign(overlay.rho_ab)
        weights = np.minimum(overlay.weight, overlay.prediction_rho.abs())
        views.append(network_view(overlay, experiment, model,
                                  overlay.eligible & (signs == np.sign(overlay.prediction_rho)), signs, weights))
    edges = pd.concat(views).reset_index()
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        edges.to_csv(stage / "network-edges.csv", index=False, float_format="%.15g")
        evidence.to_csv(stage / "crossed-correlations.csv.gz", index=False, float_format="%.15g",
                        compression={"method": "gzip", "mtime": 0})
        manifest = {"definition_commit": "674e4eb4081935dfa76c033f30d5008d0848f28e",
                    "min_abs_spearman": .35, "min_splits": 8, "pairs": len(pairs), "programs": len(programs),
                    "input_sha256": {str(p.relative_to(results)) if p.is_relative_to(results) else p.name: h
                                     for p, h in files.items()},
                    "output_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in stage.iterdir()}}
        (stage / "network-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for path in stage.iterdir():
            path.replace(output / path.name)


if __name__ == "__main__":
    main()
