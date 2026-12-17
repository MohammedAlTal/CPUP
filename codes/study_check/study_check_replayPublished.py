import numpy as np
import pandas as pd

from ..benchmark_ranking import benchmark_ranking


def replay_published(root):
    """Regroup the published-split task records and check the five reported SHERLOCK scores."""
    archives = root / "results"
    profiles = archives / "published_benchmark"
    scores = pd.read_csv(profiles / "scores.csv")
    ranking = benchmark_ranking(scores)
    reported = pd.read_csv(profiles / "ranking.csv")
    reported["pearson_rank"] = reported.pearson_rank.astype("Int64")
    pd.testing.assert_frame_equal(ranking, reported, check_dtype=False, atol=1e-11, rtol=1e-10)
    retrieval = archives / "interaction_retrieval"
    by_split = pd.read_csv(retrieval / "splits.csv").query("endpoint == 'published'")
    summary = pd.read_csv(retrieval / "summary.csv").query("endpoint == 'published'").set_index("method")
    columns = ["average_precision", "within_pair_ap", "recall20", "prevalence"]
    means = by_split.groupby("method")[columns].mean()
    np.testing.assert_allclose(means, summary.loc[means.index, columns], rtol=1e-11, atol=1e-12)
    sherlock = archives / "sherlock_comparison"
    runs = pd.read_csv(sherlock / "reported-runs.csv").query("source == 'manuscript'")
    pearson = pd.read_csv(sherlock / "scores.csv").set_index("method").pooled_pearson
    if len(runs) != 5:
        raise ValueError("Five published lab runs are required.")
    np.testing.assert_allclose(runs.pooled_pearson.mean(), pearson["sherlock"], rtol=0, atol=1e-10)
    methods = ranking.set_index("method")
    return {"source": "Archived split-level scores and five published SHERLOCK correlations",
            "profile_distance": methods.loc[["cdse_ridge", "additive_model"], "l2"].to_dict(),
            "profile_roster": len(methods), "ridge_profile_rank": int(methods.at["cdse_ridge", "l2_rank"]),
            "gene_retrieval": means.loc[["partner", "singles_tail"]].to_dict("index"),
            "sherlock_pooled_correlations": pearson.to_dict()}
