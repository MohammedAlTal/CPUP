import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from threadpoolctl import threadpool_limits

from .departure_anchor import departure_anchor
from .departure_controls import departure_controls
from .departure_profiles import departure_profiles
from .departure_programs import departure_programs
from .departure_tables import departure_tables
from .retrieval_norman import retrieval_norman
from .v1_release_files import v1_release_files


INPUTS = [
    "results/published_benchmark/profiles.npz", "results/published_benchmark/splits.csv",
    "results/published_benchmark/archive-audit.json", "results/interaction_retrieval/partner-predictions.npz",
    "results/interaction_retrieval/manifest.json", "data/program-panels/thp1-review-v1/retrieval.npz",
    "data/program-panels/residual-networks/manual.json", "data/program-panels/residual-networks/controls.npz",
    "results/variance_measurements/measurements.npz", "results/variance_measurements/manifest.json",
    "results/v1_freeze/development-predictions.csv", "mkd/ensemble/residual-network.md",
]


def departure_cli():
    """Rebuild the network and technical replication checks from fixed held-out prediction archives."""
    arg = argparse.ArgumentParser(description="Evaluate program networks of nonadditive responses.")
    arg.add_argument("--root",type=Path,default=Path.cwd())
    arg.add_argument("--refresh",action="store_true",help="Use local manual lists and refit the original controls.")
    args = arg.parse_args()
    root = args.root.resolve()
    out = root/"results/residual_networks"
    out.mkdir(exist_ok=True,parents=True)
    receipt = json.loads((root/INPUTS[4]).read_text())
    for path,expected in [(INPUTS[3],receipt["output_sha256"]["partner-predictions.npz"]),
                          (INPUTS[5],receipt["input_sha256"][INPUTS[5]])]:
        if hashlib.sha256((root/path).read_bytes()).hexdigest()!=expected:
            raise ValueError("Retrieval archive changed.")
    with np.load(root/INPUTS[3],allow_pickle=False) as source:
        archive = dict(source)
    with np.load(root/INPUTS[5],allow_pickle=False) as source:
        data = {"Norman":retrieval_norman(root/"results/published_benchmark"), "Wessels":dict(source)}
    with threadpool_limits(limits=1), TemporaryDirectory(dir=out) as tmp:
        symbols, groups, coverage = departure_programs(root, data, args.refresh)
        if args.refresh:
            departure_controls(root,data,archive,symbols,groups)
        with np.load(root/INPUTS[7],allow_pickle=False) as controls:
            profiles = {s:departure_profiles(d,s,archive,controls,symbols,groups) for s,d in data.items()}
        tables = departure_tables(profiles, symbols, groups)
        tables.update({"coverage":coverage, "original-programs":departure_anchor(root)})
        stage = Path(tmp)
        for name,frame in tables.items():
            frame.to_csv(stage/(name+".csv"),index=False,float_format="%.12g")
        manifest = dict(inputs={path:hashlib.sha256((root/path).read_bytes()).hexdigest() for path in INPUTS},
                        outputs=v1_release_files(stage), programs=len(groups), genes=sum(map(len,groups)),
                        shuffles=1999, seed=44806, matched_universe=len(symbols), call_fraction=.04,
                        direction="Score sign denotes above or below addition. Edges are undirected.",
                        source="The 104 development-pair program resamples are separate from the retrieval benchmark.")
        (stage/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
        for f in stage.iterdir():
            f.replace(out/f.name)
    print(tables["screens"].to_string(index=False))
    print(tables["edges"][["cross_check","event_support","continuous_candidate","supported"]].sum())


if __name__ == "__main__":
    departure_cli()
