"""Independent arithmetic and integrity checks for the ranking comparison."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score

from cdse_panel.retrieval_bootstrap_ap import retrieval_bootstrap_ap
from cdse_panel.retrieval_memory import retrieval_memory
from cdse_panel.retrieval_metrics import retrieval_metrics


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/interaction_retrieval"


class TestRetrievalMetrics(unittest.TestCase):
    def test_weighted_ties_match_repeated_pairs(self):
        labels = np.array([[1,0,1],[0,1,0],[0,0,0]],dtype=bool)
        scores = np.array([[.5,.5,.2],[.6,.6,.8],[.8,.5,.1]])
        weights = np.array([[1,1,1],[2,0,1],[0,2,3],[0,0,1]])
        actual = retrieval_bootstrap_ap(labels,scores,weights)
        for row,w in enumerate(weights[:-1]):
            y,x = [np.repeat(m,w,axis=0).ravel() for m in (labels,scores)]
            self.assertAlmostEqual(actual[row],average_precision_score(y,x),places=13)
        self.assertTrue(np.isnan(actual[-1]))

    def test_matched_support_keeps_prior_mass(self):
        singles = np.array([[1.,0],[0.,1],[0.,2],[1.,0.]])
        history = np.array([[0,2],[0,3]])
        query = np.array([[1,0]])
        residual = np.array([[3.,-2.],[0.,2.]])
        x = retrieval_memory(singles,history,residual,query,True)[0]
        np.testing.assert_allclose(x[:,6], x[:,10])
        self.assertAlmostEqual(x[0,10],2.,places=13)
        self.assertGreater(x[0,7],x[0,3])
        self.assertAlmostEqual(x[0,7],(6/(1+np.exp(-2))+3)/4)

    def test_no_false_discovery_cut_through_ties(self):
        labels = np.arange(120).reshape(2,60)<60
        ones = np.ones_like(labels,dtype=float)
        m,_,_ = retrieval_metrics(labels,ones,-ones,ones,ones)
        self.assertTrue(m["boundary_tie"])
        self.assertEqual(m["attainable20"],0.)
        self.assertEqual(m["average_precision"],.5)
        self.assertEqual(m["direction_correct100"],60)
        self.assertEqual(m["opposes100"],60)
        self.assertEqual(m["positive_pairs"],1)

    def test_published_and_technical_predictions_reproduce_all_splits(self):
        scores = pd.read_csv(RESULTS/"splits.csv").query("method == 'partner'")
        self.assertEqual(len(scores),15)
        with np.load(RESULTS/"partner-predictions.npz",allow_pickle=False) as store:
            for row in scores.itertuples():
                key = ("Norman" if row.endpoint=="published" else "Wessels")+str(row.split)
                y = store[row.endpoint+str(row.split)+"_labels"]
                x = store[key+"_score"]
                self.assertEqual(y.shape,(row.pairs,1000))
                self.assertEqual(len(np.unique(store[key+"_pairs"])),row.pairs)
                self.assertAlmostEqual(average_precision_score(y.ravel(),x.ravel()),row.average_precision,places=11)
                if row.endpoint=="concordant":
                    self.assertFalse((y & ~store["second_only"+str(row.split)+"_labels"]).any())

    def test_receipts_and_complete_benchmark(self):
        manifest = json.loads((RESULTS/"manifest.json").read_text())
        figures = RESULTS/"figures"
        for base,entries in [(ROOT,manifest["input_sha256"]),(RESULTS,manifest["output_sha256"]),
                             (figures,json.loads((figures/"manifest.json").read_text()))]:
            for name,digest in entries.items():
                self.assertEqual(hashlib.sha256((base/name).read_bytes()).hexdigest(),digest,name)
        curve = pd.read_csv(RESULTS/"recall.csv").pivot(index="fdp",columns="method",values="tpr")
        self.assertEqual(curve.shape,(101,16))
        self.assertTrue(np.isfinite(curve.to_numpy()).all())
        summary = pd.read_csv(RESULTS/"summary.csv").query("endpoint=='published'").set_index("method")
        for pct in [10,20,50]:
            np.testing.assert_allclose(summary.loc[curve.columns,"recall"+str(pct)],curve.loc[pct/100],atol=1e-12)

    def test_wessels_measurement_agreement_and_shared_subtraction(self):
        rows = pd.read_csv(RESULTS/"measurements.csv").query("endpoint=='concordant'")
        with np.load(ROOT/"data/program-panels/thp1-review-v1/retrieval.npz") as w:
            ok = w["support"].min(axis=1)>=30
            cut = rows.set_index("split").threshold.loc[w["folds"][ok]].to_numpy()[:,None]
            parent = w["singles"][w["parents"][ok]].sum(axis=1)
            first = w["orientation_1"][ok]-parent
            second = w["orientation_2"][ok]-w["corroboration_singles"][w["parents"][ok]].sum(axis=1)
            either_sign = (abs(first)>cut) & (abs(second)>cut)
            joint = either_sign & (first*second>0)
            self.assertEqual(((abs(first)>cut).sum(),(abs(second)>cut).sum()),(3609,1430))
            self.assertEqual((joint.sum(),either_sign.sum()-joint.sum()),(238,16))
            self.assertEqual(joint.any(axis=1).sum(),46)
            names = pd.Series(w["pairs"][ok])
            self.assertEqual(joint[names.str.match(r"^MED\d+_MED\d+$")].sum(),125)
            for residual, expected in [(first,-.73635),(second,-.23113)]:
                self.assertAlmostEqual(np.corrcoef(parent.ravel(),residual.ravel())[0,1],expected,places=5)
