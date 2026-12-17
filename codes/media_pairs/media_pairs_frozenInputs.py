from hashlib import sha256
import json


def frozen_inputs(root, cohort_hashes=None):
    """Verify the analysis design, guide metadata and original Wessels measurement receipts."""
    paths = {
        "mkd/project/planning/external/mediator-pair-design.md":
            "b1cb6c046c35d7ea40bfb892a972fb83ef90119487454eeb2955308980e650b3",
        "results/cohort_audit/external-pair-support.csv":
            "cbf1d771488791b0ec471cf8d0d6254d70f5d801d7bbc395284d2455ea6aef76",
        "results/mediator_pairs/source/guide-order-support.csv":
            "ccff3d84dbc791baaa89fe8ca60eb332e72bd151374f91d64c999eef663baaa7",
    }
    if cohort_hashes is not None:
        paths = {"results/cohort_audit/external-pair-support.csv": paths["results/cohort_audit/external-pair-support.csv"],
                 **cohort_hashes}
    release = "results/knockdown_replication"
    for name, digest, archives in [
        ("measurement-manifest.json", "47a0c87d717672d9a32a41d7d2e78f590809b05c8041049292b416f0789c9f3d",
         ["pair-support.csv", "full-residuals.csv.gz", "half-residuals.csv.gz", "guide-order-residuals.csv.gz"]),
        ("evaluation-manifest.json", "9d4cda030446b686a93e0ed98fb4c4b45936348d958b1d95a2eb031fc0838ef5",
         ["event-cutoffs.csv"]),
    ]:
        metadata = f"{release}/{name}"
        paths[metadata] = digest
        sources = json.loads((root / metadata).read_text())["output_sha256"]
        paths.update({f"{release}/{item}": sources[item] for item in archives})
    for name, digest in paths.items():
        if sha256((root / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"The frozen input has changed: {name}")
    return paths
