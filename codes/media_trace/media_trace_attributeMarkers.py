"""Describe marker contributions to the four previously selected Wessels responses."""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from .omit_one_marker import omit_one_marker
from .rank_marker_drivers import rank_marker_drivers
from .readout_leaders import readout_leaders
from .summarize_marker_evidence import summarize_marker_evidence


def main(argv=None):
    """Read marker decompositions, check arithmetic and write ranked contributions and omission decisions."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--measurement-dir", type=Path, default=Path("results/mediator_followup"))
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args(argv)
    output = args.output_dir or args.measurement_dir
    files = [args.measurement_dir / filename for filename in ("marker-contributions.csv", "program-views.csv")]
    markers, programs = [pd.read_csv(path, float_precision="round_trip") for path in files]
    drivers = rank_marker_drivers(markers)
    omissions = omit_one_marker(markers, programs)
    summary = summarize_marker_evidence(drivers, omissions)
    tables = {"marker-drivers.csv": drivers, "marker-omissions.csv": omissions, "event-summary.csv": summary,
              "readout-leaders.csv": readout_leaders(markers)}
    output.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output) as scratch:
        stage = Path(scratch)
        for name, frame in tables.items():
            frame.to_csv(stage / name, index=False, float_format="%.16g")
        manifest = {"design_commit": "9ea024b87d7fdff4604ca2d5bda82aa8b54c4f0a",
                    "input_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
                    "output_sha256": {name: hashlib.sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "attribution-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*tables, "attribution-manifest.json"]:
            (stage / name).replace(output / name)


if __name__ == "__main__":
    main()
