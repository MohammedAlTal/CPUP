import argparse
import json
from pathlib import Path

from matplotlib import rc_context

from .plot_error_norman import plot_error_norman
from .plot_error_scores import plot_error_scores
from .plot_error_subtraction import plot_error_subtraction
from .plot_error_wessels import plot_error_wessels
from .response_figure_style import FIGURE_STYLE
from .v1_release_files import v1_release_files


def error_figures():
    """Render reproducibility, shared subtraction and the two screen-specific networks."""
    arg = argparse.ArgumentParser(description="Render network measurement-error comparisons.")
    arg.add_argument("--root",type=Path,default=Path.cwd())
    base = arg.parse_args().root.resolve()/"results/measurement_error"
    out = base/"figures"
    out.mkdir(exist_ok=True)
    with rc_context(FIGURE_STYLE):
        for name,draw in [("accuracy",plot_error_scores),("subtraction",plot_error_subtraction),
                          ("wessels",plot_error_wessels),("norman",plot_error_norman)]:
            fig = draw(base)
            fig.savefig(out/(name+".png"),dpi=320,metadata={"Software":"CDSE"})
            fig.savefig(out/(name+".svg"),metadata={"Creator":"CDSE","Date":None})
    (out/"manifest.json").write_text(json.dumps(v1_release_files(out),indent=2)+"\n")
    print(out)


if __name__=="__main__":
    error_figures()
