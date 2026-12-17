"""Independently verify the Wessels rank numerator and denominator program by program."""

import numpy as np
import pandas as pd


def verify_rank_replication(measurements, results):
    """Reconstruct each nomination and the two-half decisions directly using the other four folds."""
    full = pd.read_csv(measurements / "full-residuals.csv.gz", float_precision="round_trip")
    halves = pd.read_csv(measurements / "half-residuals.csv.gz", float_precision="round_trip")
    ranks = pd.read_csv(results / "rank-comparison.csv").set_index("program_id", verify_integrity=True)
    events = pd.read_csv(results / "pair-program-decisions.csv.gz").set_index(["program_id", "pair_id"])
    anchor = halves[halves.seed.eq(4500)].set_index(["program_id", "half", "pair_id"])
    residuals = [f"{rule}_on_{unit}_residual" for rule in ("log", "linear") for unit in ("log", "cpm")]
    counts = {}
    for program, rows in full.groupby("program_id"):
        rows = rows.set_index("pair_id").sort_index()
        a = anchor.xs((program, "A"), level=("program_id", "half")).loc[rows.index, residuals].to_numpy()
        b = anchor.xs((program, "B"), level=("program_id", "half")).loc[rows.index, residuals].to_numpy()
        pooled = rows[residuals].to_numpy()
        fold = rows.development_fold.to_numpy()
        cut = np.empty_like(pooled)
        for withheld in range(1, 6):
            cut[fold == withheld] = np.quantile(np.abs(pooled[fold != withheld]), .90, axis=0)
        called = np.all(pooled > cut, axis=1).astype(int) - np.all(pooled < -cut, axis=1)
        sign = called[:, None]
        passes = (called != 0) & (sign * a > cut).all(axis=1) & (sign * b > cut).all(axis=1)
        observed = events.loc[program].loc[rows.index]
        assert np.isfinite(np.stack([a, b, pooled, cut])).all()
        np.testing.assert_array_equal(np.where(called > 0, "above", np.where(called < 0, "below", "ordinary")),
                                      observed.full_direction)
        np.testing.assert_array_equal(passes, observed.confirmed)
        expected = ranks.loc[program]
        assert len(rows) == expected.wessels_eligible_pairs == 136
        assert (called != 0).sum() == expected.wessels_candidates
        assert (passes & (called > 0)).sum() == expected.wessels_confirmed_above
        assert (passes & (called < 0)).sum() == expected.wessels_confirmed_below
        counts[program] = passes.sum()
    for program, count in counts.items():
        assert count == ranks.loc[program, "wessels_confirmed"]
        assert 1 + sum(other > count for other in counts.values()) == ranks.loc[program, "wessels_rank"]
    assert len(counts) == 32
    return sum(counts.values())
