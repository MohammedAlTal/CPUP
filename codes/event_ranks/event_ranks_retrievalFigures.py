import argparse
import json
from pathlib import Path

from matplotlib import rc_context

from .plot_retrieval_benchmark import plot_retrieval_benchmark
from .plot_retrieval_method import plot_retrieval_method
from .plot_retrieval_transfer import plot_retrieval_transfer
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import v1_release_files


def retrieval_figures():
    """Draw the worked example, benchmark and transfer comparisons as print and editable files."""
    parser = argparse.ArgumentParser(description="Render the nonadditive response figures.")
    parser.add_argument("--root", type=Path, default=Path.cwd())
    root = parser.parse_args().root.resolve()
    out = root/"results/interaction_retrieval/figures"
    out.mkdir(exist_ok=True, parents=True)
    with rc_context(FIGURE_STYLE):
        for key, plot in [("method",plot_retrieval_method), ("benchmark",plot_retrieval_benchmark),
                          ("transfer",plot_retrieval_transfer)]:
            fig = plot(root)
            fig.savefig(out/(key+".png"), dpi=320, metadata={"Software":"CDSE"})
            fig.savefig(out/(key+".svg"), metadata={"Creator":"CDSE", "Date":None})
    (out/"manifest.json").write_text(json.dumps(v1_release_files(out), indent=2)+"\n")
    print(out)


if __name__ == "__main__":
    retrieval_figures()
