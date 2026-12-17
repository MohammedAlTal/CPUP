import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl

from .plot_benchmark_gain import plot_benchmark_gain
from .plot_benchmark_scorecard import plot_benchmark_scorecard
from .plot_interaction_recall import plot_interaction_recall
from .plot_norman_evidence import plot_norman_evidence
from .plot_replication_edges import plot_replication_edges
from .plot_replication_shift import plot_replication_shift
from .plot_wessels_evidence import plot_wessels_evidence
from .plot_sherlock_replay import plot_sherlock_replay
from .replication_gallery import replication_gallery
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import v1_release_files

PLOTS = {"norman-network": plot_norman_evidence, "wessels-network": plot_wessels_evidence,
         "replication": plot_replication_shift, "relationships": plot_replication_edges,
         "scorecard": plot_benchmark_scorecard, "calibration": plot_benchmark_gain,
         "retrieval": plot_interaction_recall, "sherlock": plot_sherlock_replay}
ATLAS_INPUTS = {"replication_controls": ["control-scores"],
                "development_addition": ["development-addition", "development-marker-effects"],
                "v1_freeze": ["development-predictions"], "v1_test": ["model-metrics"],
                "graph_guided": ["contrasts", "relationships"],
                "wessels_replication": ["ensemble", "contrasts", "relationships"],
                "sherlock_comparison": ["scores", "reported-runs", "pair-diagnostics"],
                "published_benchmark": ["ranking", "diagnostics", "split-ranking", "contrasts", "interaction-curves"]}


def replication_atlas():
    """Render the main comparisons to a separate atlas with editable labels and input hashes."""
    parser = argparse.ArgumentParser(description="Render the cross-screen and published benchmark figures.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.root / "results/replication_atlas"
    paths = [Path("results") / folder / (name + ".csv") for folder, files in ATLAS_INPUTS.items() for name in files]
    inputs = {str(f): hashlib.sha256((args.root / f).read_bytes()).hexdigest() for f in paths}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp, mpl.rc_context(FIGURE_STYLE):
        stage = Path(tmp)
        for name, draw in PLOTS.items():
            fig = draw(args.root)
            fig.savefig(stage / (name+".png"), dpi=320, metadata={"Software": "CDSE"})
            fig.savefig(stage / (name+".svg"), metadata={"Creator": "CDSE", "Date": None})
            fig.clear()
        (stage / "index.html").write_text(replication_gallery(stage), encoding="utf-8")
        audit = {"input_sha256": inputs, "output_sha256": v1_release_files(stage)}
        (stage / "manifest.json").write_text(json.dumps(audit,indent=2)+"\n")
        for p in stage.iterdir():
            p.replace(output / p.name)
    print(output)


if __name__ == "__main__":
    replication_atlas()
