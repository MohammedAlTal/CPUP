from itertools import combinations
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from xml.etree import ElementTree

import matplotlib.pyplot as plt
from matplotlib.path import Path as DrawingPath
import numpy as np
import pandas as pd

from cdse_panel.knockdown_replication.plot_link_replication import plot_link_replication


class KnockdownNetworkLayout(unittest.TestCase):
    def test_straight_links_are_visible_and_every_label_is_clear(self):
        root = Path(__file__).resolve().parents[1]
        comparison = root / "results/knockdown_replication/link-comparison.csv"
        edges = pd.read_csv(comparison)
        with TemporaryDirectory() as tmp, patch("matplotlib.pyplot.close"):
            output = Path(tmp)
            plot_link_replication(comparison, output)
            svg = ElementTree.parse(output / "norman-wessels-networks.svg")
            coordinates = pd.read_csv(output / "network-node-coordinates.csv").set_index("program_id")
            fig = plt.gcf()
        try:
            fig.canvas.draw()
            ax = fig.axes[0]
            labels = [text for text in ax.texts if (text.get_gid() or "").startswith("Norman-label-")]
            self.assertEqual(len(labels), 13)
            boxes = [text.get_window_extent(fig.canvas.get_renderer()).padded(1.) for text in labels]
            self.assertFalse(any(a.overlaps(b) for a, b in combinations(boxes, 2)))
            pixels = ax.transData.transform(coordinates[["x", "y"]])
            for label in labels:
                program = label.get_gid().removeprefix("Norman-label-")
                box = label.get_window_extent(fig.canvas.get_renderer())
                center = box.get_points().mean(axis=0)
                distances = np.linalg.norm(pixels-center, axis=1)
                self.assertEqual(coordinates.index[distances.argmin()], program)
                x, y = pixels[coordinates.index.get_loc(program)]
                gap = np.hypot(max(0, box.x0-x, x-box.x1), max(0, box.y0-y, y-box.y1))
                self.assertLess(gap * 72 / fig.dpi - 7.5, 12., program)
            for a, b in edges[["program_a", "program_b"]].itertuples(index=False, name=None):
                path = DrawingPath(ax.transData.transform(coordinates.loc[[a, b], ["x", "y"]]))
                self.assertFalse(any(path.intersects_bbox(box, filled=False) for box in boxes), (a, b))
        finally:
            plt.close(fig)
        centers, routes = {}, {}
        for screen, expected in (("Norman", edges), ("Wessels", edges[edges.wessels_repeated])):
            groups = {g.attrib["id"]: g for g in svg.iter() if g.get("id", "").startswith(screen + "-link-")}
            self.assertEqual(len(groups), len(expected))
            for link in expected.itertuples():
                pair = (link.program_a, link.program_b)
                path = groups[f"{screen}-link-{pair[0]}--{pair[1]}"].find("{*}path").attrib["d"]
                self.assertEqual(re.findall(r"[A-Z]", path), ["M", "L"])
                a, b = np.array(re.findall(r"[-\d.]+", path), dtype=float).reshape(2, 2)
                if screen == "Norman":
                    centers.update({pair[0]: a, pair[1]: b})
                    routes[pair] = (a, b)
        intersections = 0
        for pair, (a, b) in routes.items():
            v = b - a
            for program, center in centers.items():
                if program not in pair:
                    t = np.clip((center-a) @ v / (v @ v), 0, 1)
                    self.assertGreater(np.linalg.norm(center-(a+t*v)), 8.5)
        for (e1, (a, b)), (e2, (c, d)) in combinations(routes.items(), 2):
            if not set(e1).isdisjoint(e2):
                continue
            u, v = b-a, d-c
            denominator = u[0]*v[1] - u[1]*v[0]
            if abs(denominator) < 1.e-10:
                continue
            x, y = c-a
            if 0 < (x*v[1]-y*v[0])/denominator < 1 and 0 < (x*u[1]-y*u[0])/denominator < 1:
                intersections += 1
                sin_angle = abs(denominator)/(np.linalg.norm(u)*np.linalg.norm(v))
                self.assertGreater(sin_angle, np.sin(np.deg2rad(30)))
        self.assertLessEqual(intersections, 8)
