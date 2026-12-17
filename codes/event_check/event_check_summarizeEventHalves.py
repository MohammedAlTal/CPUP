"""Count signed label repeats and assess the technical resolution of near-addition bands."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def summarize_event_halves(root, output_dir):
    """Check independent cell halves against the held pair's training-only cutoff and RNA tolerance."""
    root, output_dir = Path(root), Path(output_dir)
    predictions = pd.read_csv(root / "results/program_event_forecasts/predictions.csv.gz")
    repeats, bands, by_program = [], [], []
    for screen in ("norman", "wessels"):
        with np.load(output_dir / (screen + "-halves.npz")) as d:
            pairs, programs, folds, seeds, full, halves = [
                d[k] for k in ("pair_ids","programs","folds","seeds","full","halves")]
        idx = pd.MultiIndex.from_product([pairs, programs], names=["pair_id", "program"])
        rows = predictions.loc[predictions.screen.str.lower().eq(screen)].set_index(["pair_id", "program"])
        if not rows.index.is_unique or set(rows.index) != set(idx):
            raise ValueError(f"Missing or additional held-out pair–programs in {screen}.")
        rows = rows.loc[idx]
        np.testing.assert_array_equal(rows.fold, np.repeat(folds, len(programs)))
        np.testing.assert_allclose(rows.residual.to_numpy().reshape(full.shape), full, atol=1e-10, rtol=0)
        cutoff = rows.cutoff.to_numpy().reshape(full.shape)
        for fold in np.unique(folds):
            train_q90 = np.quantile(np.abs(full[folds != fold]), .9, axis=0)
            np.testing.assert_allclose(cutoff[folds == fold], np.broadcast_to(train_q90, cutoff[folds == fold].shape),
                                       atol=1e-10, rtol=0)
        positive = np.abs(full) > cutoff
        signed = np.where(positive, np.sign(full), 0)
        np.testing.assert_array_equal(rows.event_direction, signed.ravel())
        for seed, (left, right) in zip(seeds, halves):
            a, b = [np.where(np.abs(x) > cutoff, np.sign(x), 0) for x in (left, right)]
            both = (a == b) & (a != 0)
            confirmed = both & (signed == a)
            repeats.append(dict(screen=screen, seed=seed, n_pair_programs=full.size,
                                n_full=positive.sum(), n_full_both_halves_same_sign=confirmed.sum(),
                                n_A=(a != 0).sum(), n_B=(b != 0).sum(), n_A_B_same_sign=both.sum()))
            discrepancy = .5 * np.abs(left - right)
            resolution = np.empty_like(full)
            for fold in np.unique(folds):
                resolution[folds == fold] = np.quantile(discrepancy[folds != fold], .9, axis=0)
            for factor in (1.10, 1.20, 1.30):
                margin = np.log2(factor)
                inside = (np.abs(left) <= margin) & (np.abs(right) <= margin)
                resolvable = resolution <= margin
                bands.append(dict(screen=screen, seed=seed, fold_ratio=factor, margin_log2=margin,
                                  n_pair_programs=full.size, n_within_full=(np.abs(full) <= margin).sum(),
                                  n_within_both=inside.sum(), n_resolution_within=resolvable.sum(),
                                  n_within_both_and_resolved=(inside & resolvable).sum()))
                if seed == seeds[0] and factor == 1.20:
                    for j, program in enumerate(programs):
                        by_program.append(dict(screen=screen, program=program, n_pairs=len(full),
                            n_full_event=positive[:, j].sum(), n_full_confirmed=confirmed[:, j].sum(),
                            n_both_within_band=inside[:, j].sum(), n_resolution_within=resolvable[:, j].sum(),
                            n_both_within_and_resolved=(inside & resolvable)[:, j].sum(),
                            min_training_resolution_log2=resolution[:, j].min(),
                            max_training_resolution_log2=resolution[:, j].max()))
    for name, data in (("event-repeatability", repeats), ("near-addition-bands", bands),
                       ("program-technical-checks", by_program)):
        pd.DataFrame(data).to_csv(output_dir / (name + ".csv"), index=False, float_format="%.12g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path.cwd())
    p.add_argument("--output-dir", type=Path, default=Path("results/program_event_checks"))
    opts = p.parse_args()
    summarize_event_halves(opts.root, opts.output_dir)
