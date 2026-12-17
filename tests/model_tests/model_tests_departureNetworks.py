"""Reconstruct network checks independently of the figure and analysis code."""

import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
import pandas as pd

from cdse_panel.departure_rho import departure_rho

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/residual_networks"


class DepartureNetworks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.edges = pd.read_csv(OUT/"edges.csv")
        cls.profiles = pd.read_csv(OUT/"profiles.csv")
        cls.markers = pd.read_csv(OUT/"markers.csv").dropna(subset=["program"])
        cls.labels = list(cls.profiles.columns[:8])

    def test_markers_are_disjoint_and_non_target(self):
        genes = self.markers
        self.assertEqual(genes.symbol.nunique(),177)
        self.assertEqual(len(genes),177)
        self.assertEqual(genes.groupby("program").size().loc[self.labels].tolist(),[6,75,20,24,18,13,14,7])
        self.assertNotIn("NDUFA4",set(genes.symbol))
        source = json.loads((ROOT/"data/program-panels/residual-networks/manual.json").read_text())
        coverage = pd.read_csv(OUT/"coverage.csv").query("decision == 'Included'")
        for r in coverage.itertuples():
            for screen in ("norman","wessels"):
                self.assertTrue(set(r.matched_genes.split(";")) <= set(source["lists"][screen][r.program]))
        for screen,sep in [("Norman","+"),("Wessels","_")]:
            targets = {t for pair in self.profiles.loc[self.profiles.screen.eq(screen),"pair"] for t in pair.split(sep)}
            self.assertFalse(set(genes.symbol) & targets)

    def test_average_signed_scores_per_unique_query(self):
        with np.load(ROOT/"results/interaction_retrieval/partner-predictions.npz") as z:
            for screen,num,appearances in [("Norman",122,310),("Wessels",86,86)]:
                rows = []
                for split in range(1,6):
                    k = screen+str(split)
                    rows.append(pd.DataFrame(z[k+"_score"]*z[k+"_direction"],index=z[k+"_pairs"],columns=z[screen+"_genes"]))
                raw = pd.concat(rows)
                self.assertEqual(len(raw),appearances)
                average = raw.groupby(level=0).mean()
                actual = self.profiles.query("screen==@screen and view=='partner'").set_index("pair").sort_index()
                self.assertEqual(len(actual),num)
                np.testing.assert_array_equal(actual.index,average.index)
                for label,genes in self.markers.groupby("program"):
                    np.testing.assert_allclose(average[genes.symbol].mean(axis=1),actual[label],atol=1e-10,rtol=0)

    def test_signed_hits_use_global_budget(self):
        nodes = pd.read_csv(OUT/"nodes.csv")
        eligible = nodes.method.eq("partner") & nodes.reference.eq("measured")
        self.assertTrue(nodes.loc[~eligible,["recovered","calls","positive"]].isna().all().all())
        table = pd.read_csv(OUT/"events.csv")
        self.assertFalse(table.duplicated(["screen","pair","gene"]).any())
        recovered = table.called & table.positive & (table.residual*table.signed_score>0)
        np.testing.assert_array_equal(recovered,table.recovered)
        for screen,positive,hits,multi in [("Norman",765,256,25),("Wessels",13,8,0)]:
            part = table.loc[table.screen.eq(screen)]
            valid = part.loc[part.recovered]
            self.assertEqual(part.positive.sum(),positive)
            self.assertEqual(len(valid),hits)
            self.assertEqual((valid.groupby("pair").program.nunique()>=2).sum(),multi)
            for e in self.edges.itertuples():
                left = set(valid.loc[valid.program.eq(e.program_a),"pair"])
                right = set(valid.loc[valid.program.eq(e.program_b),"pair"])
                self.assertEqual(len(left & right),getattr(e,screen[0]+"_joint_hits"))

    def test_independent_wessels_arrays_and_crossed_correlations(self):
        with np.load(ROOT/"data/program-panels/thp1-review-v1/retrieval.npz") as z:
            mask = (z["support"]>=30).all(axis=1)
            idx = z["parents"][mask]
            frames = []
            for i,source in enumerate(["singles","corroboration_singles"],1):
                residual = z[f"orientation_{i}"][mask]-z[source][idx[:,0]]-z[source][idx[:,1]]
                frame = pd.DataFrame(residual,columns=z["genes"],index=z["pairs"][mask])
                frames.append(pd.DataFrame({k:frame[g.symbol].mean(1) for k,g in self.markers.groupby("program")}))
        a,b = frames
        for row in self.edges.itertuples():
            u,v = row.program_a,row.program_b
            for expected,x,y in [(row.forward,a[u],b[v]),(row.reverse,b[u],a[v]),
                                 (row.W_shared,a[u],a[v]),(row.W_measured,b[u],b[v])]:
                self.assertAlmostEqual(expected,x.rank().corr(y.rank()),places=10)
        self.assertEqual((self.edges.W_measured*self.edges.W_shared>0).sum(),21)
        self.assertFalse(self.edges.cross_check.any())

    def test_matched_marker_reference_and_signs(self):
        e = self.edges
        five = e[["N_measured","N_partner","W_shared","W_measured","W_partner"]]
        consistent = (five>0).all(axis=1) | (five<0).all(axis=1)
        weakest = five.abs().min(axis=1).where(consistent,0)
        np.testing.assert_allclose(weakest,e.weakest,atol=1e-10)
        maxima = pd.read_csv(OUT/"null-maxima.csv").maximum
        self.assertEqual(len(maxima),1999)
        for r in e.itertuples():
            self.assertAlmostEqual((1+(maxima>=r.weakest-1e-10).sum())/2000,r.max_p)
            self.assertGreaterEqual(r.max_p,r.matched_p)
        self.assertEqual((e.stable & (e.weakest>=.3)).sum(),4)
        self.assertFalse(e.supported.any())

    def test_original_anchor_on_development_only(self):
        frame = pd.read_csv(OUT/"original-programs.csv")
        self.assertEqual(len(frame),6)
        self.assertTrue(frame.pairs.eq(104).all())
        self.assertTrue(frame.draws.eq(300).all())
        self.assertEqual((frame.cell_low*frame.cell_high>0).sum(),4)
        self.assertTrue((frame.parent_min*frame.parent_max>0).all())

    def test_rank_ties_and_undefined_edges(self):
        a = np.array([[3.,2],[1,3],[2,3],[3,1]])
        np.testing.assert_allclose(departure_rho(a),pd.DataFrame(a).corr(method="spearman"),atol=1e-14)
        with self.assertRaises(ValueError):
            departure_rho(np.ones((5,2)))

    def test_receipts(self):
        manifest = json.loads((OUT/"manifest.json").read_text())
        figures = OUT/"figures"
        saved = json.loads((figures/"manifest.json").read_text())
        self.assertEqual(len(saved),10)
        for base,entries in [(ROOT,manifest["inputs"]),(OUT,manifest["outputs"]),(figures,saved)]:
            for path,digest in entries.items():
                self.assertEqual(hashlib.sha256((base/path).read_bytes()).hexdigest(),digest,path)
