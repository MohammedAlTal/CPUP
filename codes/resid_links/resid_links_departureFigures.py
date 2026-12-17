import argparse
import json
from pathlib import Path

from matplotlib import rc_context

from .plot_departure_anchor import plot_departure_anchor
from .plot_departure_arrays import plot_departure_arrays
from .plot_departure_evidence import plot_departure_evidence
from .plot_departure_network import plot_departure_network
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import v1_release_files


def departure_figures():
    """Export five labeled network figures with editable vector text and print-resolution PNGs."""
    arg = argparse.ArgumentParser(description="Render the residual network review.")
    arg.add_argument("--root",type=Path,default=Path.cwd())
    base = arg.parse_args().root.resolve()/"results/residual_networks"
    out = base/"figures"
    out.mkdir(exist_ok=True)
    with rc_context(FIGURE_STYLE):
        for name,fig in [("norman",plot_departure_network(base,"Norman")),
                         ("wessels",plot_departure_network(base,"Wessels")),
                         ("arrays",plot_departure_arrays(base)),("evidence",plot_departure_evidence(base)),
                         ("original",plot_departure_anchor(base))]:
            fig.savefig(out/(name+".png"),dpi=320,metadata={"Software":"CDSE"})
            fig.savefig(out/(name+".svg"),metadata={"Creator":"CDSE","Date":None})
    (out/"manifest.json").write_text(json.dumps(v1_release_files(out),indent=2)+"\n")
    print(out)


if __name__=="__main__":
    departure_figures()
