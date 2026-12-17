"""Independent checks of the source-defined endpoint, without using the CDSE label or recall code."""

from pathlib import Path
import unittest

import numpy as np
import pandas as pd


BASE = Path(__file__).resolve().parents[1] / "results/published_benchmark"


class RetrievalReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with np.load(BASE / "profiles.npz", allow_pickle=False) as data:
            table = pd.DataFrame(data["expression"], index=data["condition"], columns=data["genes"])
        ids = table.index[~table.index.str.contains("ctrl")]
        left, right = zip(*(name.split("+") for name in ids))
        a = table.loc[[name + "+ctrl" for name in left]].to_numpy()
        b = table.loc[[name + "+ctrl" for name in right]].to_numpy()
        control = table.loc["ctrl"].to_numpy()
        y = table.loc[ids].to_numpy()
        cls.ids = ids
        cls.residual = y - (a + b - control)
        # The authors' serialized additive predictions use two sequential single-precision sums.
        ref = control.astype("f4") + (a-control).astype("f4") + (b-control).astype("f4")
        cls.archived_residual = y - ref
        cls.no_change = control - ref
        cls.splits = pd.read_csv(BASE / "splits.csv")
        # Match the boundaries rounded in the authors' rendered analysis, independently of the CLI.
        cls.labels = (cls.residual < -0.2138857) | (cls.residual > 0.2017037)

    def test_endpoint_concentration_and_multiplicity(self):
        """Pin the finite fixture's class imbalance, threshold sensitivity and repeated pair support."""
        self.assertEqual(self.labels.shape, (124, 1000))
        self.assertEqual(self.labels.sum(), 5035)
        alternate = (self.archived_residual < -0.2138857) | (self.archived_residual > 0.2017037)
        np.testing.assert_array_equal(self.labels, alternate)
        self.assertEqual((~self.labels.any(axis=1)).sum(), 5)
        self.assertEqual((~self.labels.any(axis=0)).sum(), 196)
        self.assertEqual(np.sort(self.labels.sum(axis=1))[-10:].sum(), 2194)
        held = self.splits[self.splits.train.ne("train")]
        self.assertEqual(len(held), 310)
        self.assertEqual(held.perturbation.nunique(), 122)
        self.assertFalse(held.duplicated(["seed", "perturbation"]).any())
        self.assertTrue(held.groupby(["seed", "train"]).size().eq(31).all())

    def test_published_no_change_envelope(self):
        """Recreate the published no-change curve independently with grouped cumulative ranks."""
        table = pd.read_csv(BASE / "published-curves.csv")
        published = table[table.method.eq("no_change")].sort_values("fdp")
        curves, counts = [], []
        for _, split in self.splits.groupby("seed"):
            query = split.loc[split.train.ne("train"), "perturbation"]
            idx = self.ids.get_indexer(query)
            self.assertTrue((idx >= 0).all())
            truth = self.labels[idx].ravel()
            counts.append(truth.sum())
            ranked = pd.DataFrame({"score": abs(self.no_change[idx]).ravel(), "hit": truth})
            ranked = ranked.sort_values("score", ascending=False, kind="stable")
            tp = ranked.hit.cumsum()
            fp = (~ranked.hit).cumsum()
            ranked["fdp"] = fp / (tp + fp)
            ranked["recall"] = tp / truth.sum()
            ordered = ranked.sort_values("fdp", kind="stable")
            envelope = ordered.recall.cummax().groupby(ordered.fdp).mean()
            curves.append(np.interp(np.linspace(0, 1, 101), envelope.index, envelope, left=0, right=1))
        self.assertEqual(counts, [2539, 2129, 2708, 1746, 3088])
        np.testing.assert_allclose(np.mean(curves, axis=0), published.tpr, atol=1e-12, rtol=0)
