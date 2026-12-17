import numpy as np


def measurement_scenarios(data, dataset, center_ids):
    """Enumerate prespecified disjoint-cell tests without selecting any partition by results."""
    center_idx = [list(data["programs"]).index(gene_set) for gene_set in center_ids]
    all_rows = np.arange(len(data["pair_ids"]))
    halves = data["half_double"]
    counts = data["half_double_cells"]
    primary = int(data["seeds"][0])
    for i, seed in enumerate(data["seeds"]):
        yield ("mixed", int(seed), all_rows, halves[i][:, :, center_idx], halves[i],
               counts[i], counts[i], center_ids)
    center = halves[0][:, :, center_idx]
    yield ("quarter_center", primary, all_rows, data["quarter_center"], halves[0],
           data["quarter_center_cells"], counts[0], center_ids)
    yield ("family_parents", primary, all_rows, center, halves[0], counts[0], counts[0], center_ids)
    for mode, name in [("glycolysis_only", "glycolytic_enzymes"), ("g1s_only", "g1s_replication")]:
        k = list(center_ids).index(name)
        yield (mode, primary, all_rows, center[:, :, k:k+1], halves[0], counts[0], counts[0], [name])
    if dataset == "wessels":
        rows = data["guide_pair_idx"]
        yield ("matched_mixed", primary, rows, center[:, rows], halves[0][:, rows],
               counts[0][:, rows], counts[0][:, rows], center_ids)
        for i, name in enumerate(["guide_primary", "guide_swapped"]):
            both = data["guide_double"][i]
            n = data["guide_double_cells"][i]
            yield (name, primary, rows, both[:, :, center_idx], both, n, n, center_ids)
