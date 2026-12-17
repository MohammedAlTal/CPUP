"""Rebuild unmasked, unclipped additive residuals for each disjoint cell half."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from ..cross_panel_inputs.audit_pair_views import audit_pair_views
from ..cross_panel_inputs.marker_design import marker_design
from ..cross_panel_inputs.selected_cells import selected_cells
from ..family_inputs.control_genes import GEO
from ..response_half_mask import response_half_mask
from .native_departure import native_departure


def measure_event_halves(root, screen, output_dir, geo=GEO):
    """Measure complete and half-specific program departures only on the registered development pairs."""
    root, output_dir = Path(root), Path(output_dir)
    with np.load(root / f"results/family_inputs/{screen}.npz") as d:
        programs, a, b, folds, targets, singles, observed = [
            d[k] for k in ("anchor_ids", "target_a", "target_b", "folds", "targets", "full_anchor", "dev_anchor")]
    _, weights, _ = marker_design(root, programs.tolist())
    cells, counts, pairs = selected_cells(root, screen, geo, weights.index)
    pair_ids = np.char.add(np.char.add(a, "+"), b)
    pairs = pairs.loc[pair_ids]
    np.testing.assert_array_equal(folds, pairs.development_fold)
    ids = pd.Index(targets)
    full = observed - singles[ids.get_indexer(a)] - singles[ids.get_indexer(b)]
    strata = ["condition_role", "condition", "gemgroup"] if screen == "norman" else [
        "condition_role", "condition", "construct", "gemgroup"]
    blocks = list(cells.groupby(strata, sort=True).indices.values())
    reference_seed = {"norman": 4480, "wessels": 4500}[screen]
    seeds = np.arange(reference_seed, reference_seed + 10)
    partition_receipt = pd.read_csv(root / f"results/cross_panel_inputs/{screen}-partitions.csv").query("view == 'half'")
    halves = []
    with threadpool_limits(limits=1):
        measured = native_departure(cells, counts, np.ones(len(cells), bool), weights.to_numpy(), pairs)
        np.testing.assert_allclose(measured, full, atol=1e-10, rtol=0)
        for seed in seeds:
            first = response_half_mask(len(cells), blocks, seed)
            split = (first, ~first)
            audit = pd.DataFrame(audit_pair_views(cells, *split, screen, "half", int(seed)))
            keys = ["half", "role"]
            prior = partition_receipt.loc[partition_receipt.seed.eq(seed)]
            left = audit.set_index(keys).sort_index()
            pd.testing.assert_frame_equal(left, prior.set_index(keys).sort_index()[left.columns])
            halves.append([native_departure(cells, counts, keep, weights.to_numpy(), pairs) for keep in split])
    output_dir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output_dir / (screen + "-halves.npz"), pair_ids=pair_ids, programs=programs,
                        folds=folds, seeds=seeds, full=full, halves=np.stack(halves))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--screen", choices=["norman","wessels"], required=True)
    p.add_argument("--output-dir", type=Path, default=Path("results/program_event_checks"))
    opts = p.parse_args()
    measure_event_halves(opts.root, opts.screen, opts.output_dir)
