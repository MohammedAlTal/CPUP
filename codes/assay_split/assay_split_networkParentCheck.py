"""Audit split-cell program links with SciPy and omit each perturbation parent in turn."""

import argparse
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def main():
    """Recompute ten split graphs, then rerank the 4480 measurements after each target omission."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--half-dir", type=Path, help="Override the half-residuals input directory.")
    parser.add_argument("--network-dir", type=Path, help="Override the network input/output directory.")
    args = parser.parse_args()
    results = args.root / "results"
    half_dir = args.half_dir or results / "program_repeatability"
    network_dir = args.network_dir or results / "program_repeatability/networks"
    readouts = ["log_on_log_residual", "linear_on_log_residual",
                "log_on_cpm_residual", "linear_on_cpm_residual"]
    seeds = list(range(4480, 4490))

    metadata = pd.read_csv(results / "pair_split/pairs.csv",
                           usecols=["target_a", "target_b", "development_fold", "split"])
    pairs = metadata.loc[metadata.split.eq("development")].copy()
    pairs.index = pairs.target_a + "+" + pairs.target_b
    pairs = pairs.sort_index()
    parents = sorted(set(pairs.target_a) | set(pairs.target_b))
    endpoints = pd.read_csv(results / "shared_panel_freeze/endpoints.csv")
    primary = endpoints.loc[endpoints.role.eq("primary")].set_index("program_id").sort_index()
    programs = primary.index
    markers = pd.read_csv(results / "shared_panel_freeze/markers.csv")
    marker_sets = markers.groupby("program_id").stable_gene_id.agg(set)
    keys = pd.MultiIndex.from_tuples(combinations(programs, 2), names=["program_a", "program_b"])
    overlap = np.array([len(marker_sets[a] & marker_sets[b]) for a, b in keys])

    half = pd.read_csv(half_dir / "half-residuals.csv.gz", float_precision="round_trip")
    if (len(pairs) != 104 or len(programs) != 32 or not pairs.index.is_unique or
            len(half) != len(pairs) * len(programs) * len(seeds) * 2 or
            set(half.pair_id) != set(pairs.index) or set(half.program_id) != set(programs) or
            set(half.seed) != set(seeds) or set(half.half) != {"A", "B"} or
            not half.development_fold.eq(half.pair_id.map(pairs.development_fold)).all()):
        raise ValueError("Half measurements do not match the frozen Norman development design.")

    left, right = np.triu_indices(len(programs), k=1)
    columns = pd.MultiIndex.from_product([readouts, ["A", "B"], programs])
    full_cross = []
    omitted_cross = []
    n_retained = []
    for seed, measurements in half.groupby("seed", sort=True):
        table = measurements.pivot(index="pair_id", columns=["half", "program_id"], values=readouts)
        aligned = table.reindex(index=pairs.index, columns=columns).to_numpy()
        if not np.isfinite(aligned).all():
            raise ValueError(f"Missing or non-finite half measurements in seed {seed}.")
        data = aligned.reshape(len(pairs), len(readouts), 2 * len(programs))
        omissions = [None, *parents] if seed == seeds[0] else [None]
        for parent in omissions:
            retain = ~(pairs.target_a.eq(parent) | pairs.target_b.eq(parent))
            crossed = []
            for index in range(len(readouts)):
                # Rerank after dropping pairs so Spearman uses the retained pairs' ranks.
                correlations = spearmanr(data[retain, index, :], axis=0).statistic
                cross = correlations[:len(programs), len(programs):]
                crossed.extend([cross[left, right], cross[right, left]])
            if parent is None:
                full_cross.append(crossed)
            else:
                omitted_cross.append(crossed)
                n_retained.append(int(retain.sum()))
    full_cross = np.asarray(full_cross)
    omitted_cross = np.asarray(omitted_cross)
    if not np.isfinite(full_cross).all() or not np.isfinite(omitted_cross).all():
        raise ValueError("A retained program became constant in a correlation comparison.")

    # Compare all edge memberships, signs, repeat counts, weights and exclusions to the archive.
    minimum, maximum = full_cross.min(axis=1), full_cross.max(axis=1)
    signs = (minimum >= .35).astype(int) - (maximum <= -.35).astype(int)
    repeats = ((signs == signs[0]) & (signs[0] != 0)).sum(axis=0)
    weights = np.maximum(np.maximum(minimum[0], -maximum[0]), 0)
    supported = (repeats >= 8) & (overlap == 0)
    catalog = pd.read_csv(network_dir / "network-edges.csv")
    actual = catalog.query("experiment == 'split_cells' and view == 'all_scales'").set_index(keys.names)
    pd.testing.assert_index_equal(actual.sort_index().index, keys)
    actual = actual.loc[keys]
    np.testing.assert_array_equal(actual.shared_markers, overlap)
    np.testing.assert_array_equal(actual.eligible, supported)
    np.testing.assert_array_equal(actual.n_repeated_splits, repeats)
    np.testing.assert_array_equal(actual.sign, np.array(["negative", "mixed", "positive"])[signs[0] + 1])
    np.testing.assert_allclose(actual.weight, weights, atol=1e-12, rtol=0)

    # A positive signed score means agreement with the full-development reference edge sign.
    summaries = []
    for edge in np.flatnonzero(supported):
        a, b = keys[edge]
        signed = omitted_cross[:, :, edge] * signs[0, edge]
        weakest = signed.min(axis=1)
        worst = int(np.argmin(weakest))
        below = weakest < .35
        summaries.append({
            "program_a": a, "program_b": b, "label_a": primary.at[a, "endpoint_label"],
            "label_b": primary.at[b, "endpoint_label"], "seed": seeds[0],
            "direction": actual.sign.iloc[edge], "supporting_full_splits": int(repeats[edge]),
            "full_min_signed_rho": weights[edge], "parents_checked": len(parents),
            "omissions_retaining_threshold": int((~below).sum()),
            "omissions_with_any_sign_flip": int((signed < 0).any(axis=1).sum()),
            "omissions_with_all_signs_flipped": int((signed < 0).all(axis=1).sum()),
            "weakest_signed_rho_after_omission": weakest[worst], "worst_omitted_parent": parents[worst],
            "pairs_retained_at_worst": n_retained[worst],
            "parents_losing_threshold": "|".join(parent for parent, lost in zip(parents, below) if lost),
        })
    report = pd.DataFrame(summaries).sort_values(["full_min_signed_rho", "program_a", "program_b"],
                                                 ascending=[False, True, True])
    output = network_dir / "network-parent-check.csv"
    with TemporaryDirectory(dir=network_dir) as staging:
        staged = Path(staging) / output.name
        report.to_csv(staged, index=False, float_format="%.15g")
        staged.replace(output)
    counts = report.direction.value_counts().to_dict()
    robust = report.omissions_retaining_threshold.eq(len(parents)).sum()
    print(f"Verified {len(keys)} comparisons and {len(report)} supported links {counts}. "
          f"{robust} links retain the 4480 threshold under every parent omission.")


if __name__ == "__main__":
    main()
