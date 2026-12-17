"""Independently reconstruct the cluster-selected gene IDs from ranked single responses."""
import numpy as np
from sklearn.cluster import KMeans
from threadpoolctl import threadpool_limits


def reconstruct_center_pool(training_shifts, gene_ids, variance_ranking):
    """Group the top 500 unit-length profiles and recover the ten closest genes per center."""
    candidates = np.sort(variance_ranking[:500])
    profiles = training_shifts[:, candidates].T.copy()
    profiles -= profiles.mean(axis=1, keepdims=True)
    profiles /= np.sqrt(np.sum(profiles**2, axis=1, keepdims=True))
    with threadpool_limits(limits=1):
        estimator = KMeans(n_clusters=7, n_init=10, algorithm="lloyd", random_state=4480)
        labels = estimator.fit_predict(profiles)
        distances = estimator.transform(profiles)
    representatives = []
    for cluster in range(7):
        in_cluster = np.flatnonzero(labels == cluster)
        if len(in_cluster) < 10:
            raise ValueError("Fewer than ten distinct genes in a registered center cluster.")
        ordered = np.lexsort((gene_ids[candidates[in_cluster]], distances[in_cluster, cluster]))
        representatives.extend(candidates[in_cluster[ordered[:10]]])
    return np.sort(representatives)
