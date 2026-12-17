from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from cdse_panel.evaluate_frozen_v1 import evaluate_frozen_v1


class TestV1FreezeReplay(unittest.TestCase):
    def test_reuse_archives_and_reject_changed_forecasts_before_raw_access(self):
        """Replay the released archive and detect an altered forecast without calling the raw reader."""
        source = Path(__file__).resolve().parents[1] / "results"
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            results = root / "results"
            results.mkdir()
            for name in ("v1_freeze", "v1_test_measurements", "v1_test"):
                shutil.copytree(source / name, results / name)
            for name in ("v1_freeze.sha256", "v1_unblinding.json"):
                shutil.copyfile(source / name, results / name)
            with patch("cdse_panel.evaluate_frozen_v1.measure_locked_doubles",
                       side_effect=AssertionError("The archived evaluation must not read raw outcomes")) as raw:
                self.assertEqual(evaluate_frozen_v1(root, root / "absent"), results / "v1_test")
                forecast = results / "v1_freeze/locked-predictions.csv"
                forecast.write_bytes(forecast.read_bytes() + b"\n")
                with self.assertRaises(ValueError):
                    evaluate_frozen_v1(root, root / "absent")
                raw.assert_not_called()
