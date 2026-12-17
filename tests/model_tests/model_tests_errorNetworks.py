"""Reconstruct the network targets, partitions and validation controls independently."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from cdse_panel.error_cross import error_cross
from cdse_panel.error_deal import error_deal
from cdse_panel.error_estimates import error_estimates
from cdse_panel.error_evaluate import error_evaluate


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT/"results/measurement_error"
DATA = ROOT/"data/program-panels/measurement-error"


class ErrorNetworks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with np.load(DATA/"wessels.npz",allow_pickle=False) as blob:
            cls.w = dict(blob)
        cls.summary = pd.read_csv(BASE/"summary.csv")

    def test_each_cell_once_and_orientation_preserved(self):
        blocks = {(0,-1,"a",0):np.arange(5),(0,-1,"b",1):np.arange(5,21),
                  (1,0,"c",0):np.arange(21,32),(1,1,"d",0):np.arange(32,43)}
        out = error_deal(blocks,43,42)
        self.assertEqual(np.ptp(np.bincount(out[:21])),1)
        self.assertTrue((out[21:32]%2==0).all() and (out[32:]%2==1).all())
        with self.assertRaises(ValueError):
            error_deal(blocks,44,42)
        with self.assertRaises(ValueError):
            error_deal({**blocks,(2,-1,"c",1):np.array([1])},43,42)

    def test_both_cohorts_reuse_only_between_allocations(self):
        for screen,total,shape in [("wessels",22966,(50,4,86,8)),("norman",80400,(50,4,104,4))]:
            with np.load(DATA/(screen+".npz"),allow_pickle=False) as data:
                n = data["support"]
                self.assertEqual(data["views"].shape,shape)
                self.assertTrue((n.sum(axis=(1,2))==total).all())
                self.assertTrue((np.ptp(n.sum(1),axis=0)==0).all())
                self.assertTrue((n>0).all())
                self.assertEqual(len(set(map(tuple,data["parents"]))),shape[2])
                if screen=="wessels":
                    self.assertTrue((np.ptp(n[:,:,:24],axis=1)<=1).all())
                    self.assertEqual(n[:,:,24:].min(),15)
                    self.assertEqual(data["support_without_L1"].min(),6)
                else:
                    self.assertTrue((np.ptp(n,axis=1)<=1).all())

    def test_ordinary_minus_cross_is_difference_covariance(self):
        views = self.w["views"][0,:2]
        within,cross = error_cross(views)
        rank = rankdata(views,axis=1)
        z = (rank-rank.mean(1,keepdims=True))/rank.std(1,keepdims=True)
        diff = z[0]-z[1]
        np.testing.assert_allclose(within-cross,diff.T @ diff/(2*len(diff)),atol=1e-12)
        np.testing.assert_allclose(error_cross(views[::-1])[1],cross,atol=1e-12)
        np.testing.assert_allclose(error_cross(views**3)[1],cross,atol=1e-12)
        with self.assertRaises(ValueError):
            error_cross(np.ones((2,5,2)))

    def test_sign_and_positivity_constraints(self):
        a = self.w["views"][1,0]
        # Reverse the ranks while keeping the pooled comparator nonconstant.
        fits,mode,_ = error_estimates(np.stack([a,-2*a]),self.w["parents"])
        np.testing.assert_allclose(fits["adaptive"],0,atol=1e-13)
        np.testing.assert_allclose(fits["scalar"],0,atol=1e-13)
        fits,mode,_ = error_estimates(self.w["views"][1,:2],self.w["parents"])
        self.assertGreaterEqual(np.linalg.eigvalsh(fits["adaptive"]).min(),-1e-12)
        self.assertTrue((mode["retained"]<=mode["eigenvalue"].clip(0)).all())
        self.assertTrue(((mode["weight"]>=0)&(mode["weight"]<=1)).all())

    def test_held_out_outcomes_cannot_change_fitting_side(self):
        views = self.w["views"][:1].copy()
        tag = {"views":views,"parents":self.w["parents"],"programs":self.w["programs"]}
        before = error_evaluate(tag,"primary")
        views[0,2] = views[0,2,::-1]
        after = error_evaluate(tag,"primary")
        pd.testing.assert_frame_equal(before["modes"].query("side==0"),after["modes"].query("side==0"))
        self.assertFalse(np.allclose(before["allocations"].forward_mse,after["allocations"].forward_mse))

    def test_reconstruct_held_out_risk(self):
        rows = pd.read_csv(BASE/"allocations.csv").query("setting=='primary'")
        for j,views in enumerate(self.w["views"]):
            ref = rows[rows.seed.eq(44810+j)].set_index("method")
            loss = []
            for a,b,x,y in (views,views[[2,3,0,1]]):
                ranks = [pd.DataFrame(z).rank().to_numpy() for z in (a,b,x,y)]
                within = (np.corrcoef(ranks[0].T)+np.corrcoef(ranks[1].T))/2
                xy = np.corrcoef(np.hstack(ranks[2:]).T)[:8,8:]
                target = (xy+xy.T)/2
                idx = np.triu_indices(8,1)
                loss.append([np.mean((within[idx]-target[idx])**2),np.mean(target[idx]**2)])
            np.testing.assert_allclose(np.mean(loss,axis=0),ref.loc[["within","zero"],"mse"],atol=1e-11,rtol=0)

    def test_degenerate_rankings_disclosed(self):
        primary = self.summary.query("setting=='primary'").set_index("method")
        self.assertEqual(primary.at["scalar","rank_valid"],9)
        self.assertTrue(np.isnan(primary.at["scalar","rank_agreement"]))
        self.assertEqual(primary.at["zero","rank_valid"],0)
        self.assertTrue(np.isnan(primary.at["zero","rank_agreement"]))
        self.assertEqual(primary.at["adaptive","rank_valid"],50)

    def test_receipts(self):
        receipt = json.loads((BASE/"manifest.json").read_text())
        images = BASE/"figures"
        exports = json.loads((images/"manifest.json").read_text())
        self.assertEqual(len(exports),8)
        for base,hashes in [(ROOT,receipt["inputs"]),(BASE,receipt["outputs"]),(images,exports)]:
            for path,sha in hashes.items():
                self.assertEqual(hashlib.sha256((base/path).read_bytes()).hexdigest(),sha,path)
