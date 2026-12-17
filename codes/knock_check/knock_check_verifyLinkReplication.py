"""Check the network comparisons directly with SciPy's Spearman correlations."""

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def verify_link_replication(measurements, results):
    """Independently reproduce every link's strength, recurrence and decision in all four comparisons."""
    halves = pd.read_csv(measurements / "half-residuals.csv.gz", float_precision="round_trip")
    orders = pd.read_csv(measurements / "guide-order-residuals.csv.gz", float_precision="round_trip")
    expected = pd.read_csv(results / "link-comparison.csv")
    sign = expected.norman_sign.map({"positive": 1, "negative": -1}).to_numpy()
    programs = pd.Index(sorted(halves.program_id.unique()))
    left, right = programs.get_indexer(expected.program_a), programs.get_indexer(expected.program_b)
    assert len(expected) == 29 and len(programs) == 32 and min(left.min(), right.min()) >= 0
    designs = {"wessels": halves, "mixed86": halves[halves.pair_id.isin(orders.pair_id)],
               "order": orders[orders.assignment.eq("primary")], "swapped_order": orders[orders.assignment.eq("swapped")]}
    for design, dataset in designs.items():
        supported = []
        for seed, split in dataset.groupby("seed", sort=True):
            aligned = []
            for rule in ("log", "linear"):
                for unit in ("log", "cpm"):
                    col = f"{rule}_on_{unit}_residual"
                    wide = split.pivot(index="pair_id", columns=["half", "program_id"], values=col)
                    a, b = wide["A"][programs], wide["B"][programs]
                    rho = spearmanr(a, b, axis=0).statistic[:len(programs), len(programs):]
                    aligned.extend((rho[left, right] * sign, rho[right, left] * sign))
            minimum = np.min(aligned, axis=0)
            supported.append(minimum >= .35)
            if seed == 4500:
                np.testing.assert_allclose(minimum, expected[design + "_min_aligned_rho"], atol=1e-12)
                np.testing.assert_allclose(np.max(aligned, axis=0), expected[design + "_max_aligned_rho"], atol=1e-12)
        minimum_count = 8 if design in ("wessels", "mixed86") else 1
        assert len(supported) == (10 if minimum_count == 8 else 1)
        counts = np.sum(supported, axis=0)
        np.testing.assert_array_equal(counts, expected[design + "_supporting_splits"])
        np.testing.assert_array_equal(supported[0] & (counts >= minimum_count), expected[design + "_repeated"])
    return len(expected)
