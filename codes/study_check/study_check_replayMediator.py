import pandas as pd

from ..mediator_followup.attribute_markers import main as attribute_markers
from ..mediator_followup.plot_guide_markers import plot_guide_markers
from ..mediator_followup.verify_attribution import verify_attribution
from .check_replay_tables import check_replay_tables


def replay_mediator(root, output):
    """Rebuild contributions and omissions from the Wessels marker and expression measurements."""
    source = root / "results/mediator_followup"
    attribute_markers(["--measurement-dir", str(source), "--output-dir", str(output)])
    files = ["event-summary.csv", "marker-drivers.csv", "marker-omissions.csv", "readout-leaders.csv"]
    check_replay_tables(output, source, files)
    verified = verify_attribution(source, output)
    plot_guide_markers(source / "order-summary.csv", output / "marker-drivers.csv", output / "figures")
    case = "pair_id == 'MED22+MED24' and program_id == 'ribosome_biogenesis_nucleolar'"
    views = pd.read_csv(source / "program-views.csv").query(case)
    pooled = views.query("assignment == 'pooled' and rule == 'log' and readout == 'log'").iloc[0]
    summary = pd.read_csv(output / "event-summary.csv").query(case).iloc[0]
    return {"source": "Released marker CPM and program views pooled by guide order and reference half",
            "independent_checks": verified, "observed_log2": float(pooled.observed_shift),
            "addition_log2": float(pooled.expected_shift), "order_reference_views_passing": int(summary.views_passing_of_four),
            "weakest_cutoff_ratio": float(summary.weakest_order_ratio), "top_three_markers": summary.top_three}
