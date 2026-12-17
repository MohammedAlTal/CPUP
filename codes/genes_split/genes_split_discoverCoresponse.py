"""Learn marker sets from an explicitly selected training single-target RNA matrix."""
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits


def discover_coresponse(training_shifts, stable_ids):
    """Cluster the 500 most variable training profiles and retain the ten nearest genes per group."""
    x = np.asarray(training_shifts, dtype=np.float64)
    ids = np.asarray(stable_ids, dtype=str)
    if (x.ndim != 2 or x.shape[0] < 3 or x.shape[1] != len(ids) or len(ids) < 500
            or not np.isfinite(x).all() or len(set(ids)) != len(ids)):
        raise ValueError("Incomplete training single RNA or eligible gene axis.")
    variance = x.var(axis=0)
    selected = np.lexsort((ids, -variance))[:500]
    if variance[selected].min() <= 0:
        raise ValueError("Fewer than 500 variable eligible genes on these training singles.")
    # Keep a canonical gene order for the seeded optimization.
    selected = selected[np.argsort(ids[selected])]
    profiles = x[:, selected].T.copy()
    profiles -= profiles.mean(axis=1, keepdims=True)
    profiles /= np.linalg.norm(profiles, axis=1, keepdims=True)
    with threadpool_limits(limits=1):
        clusters = KMeans(n_clusters=7, init="k-means++", n_init=10, random_state=4480,
                          algorithm="lloyd", max_iter=300).fit(profiles)
    records = []
    for cluster, center in enumerate(clusters.cluster_centers_):
        members = np.flatnonzero(clusters.labels_ == cluster)
        if len(members) < 4:
            continue
        distances = ((profiles[members] - center) ** 2).sum(axis=1)
        order = np.lexsort((ids[selected[members]], distances))[:10]
        for rank, position in enumerate(order, start=1):
            gene = selected[members[position]]
            records.append((cluster, int(gene), ids[gene], rank, len(order), len(members), variance[gene],
                            distances[position]))
    panel = pd.DataFrame(records, columns=["cluster", "gene_index", "stable_gene_id", "marker_rank",
                                          "panel_size", "cluster_size", "single_shift_variance",
                                          "squared_centroid_distance"])
    if panel.empty or panel.cluster.nunique() < 3:
        raise ValueError("Fewer than three cluster panels meet the four-gene minimum.")
    # Canonical names are local to this fit, ordered by the smallest retained stable ID.
    cluster_order = panel.groupby("cluster").stable_gene_id.min().sort_values().index
    names = {cluster: f"COR{number}" for number, cluster in enumerate(cluster_order, 1)}
    panel["panel"] = panel.pop("cluster").map(names)
    return panel.sort_values(["panel", "marker_rank"], ignore_index=True)
