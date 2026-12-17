import hashlib
import json

import pandas as pd


def followup_inputs(root):
    """Verify the frozen replication archives and select exactly the four eight-of-ten events."""
    location = root / "results/knockdown_replication"
    sources = {
        "measurement-manifest.json": ("47a0c87d717672d9a32a41d7d2e78f590809b05c8041049292b416f0789c9f3d",
                                      ["guide-order-residuals.csv.gz", "pair-support.csv"]),
        "evaluation-manifest.json": ("9d4cda030446b686a93e0ed98fb4c4b45936348d958b1d95a2eb031fc0838ef5",
                                     ["pair-program-decisions.csv.gz"]),
    }
    receipts = {}
    for manifest, (digest, names) in sources.items():
        body = (location / manifest).read_bytes()
        if hashlib.sha256(body).hexdigest() != digest:
            raise ValueError(f"Prior Wessels release changed: {manifest}")
        receipt = json.loads(body)
        receipts[manifest] = digest
        for name in names:
            if hashlib.sha256((location / name).read_bytes()).hexdigest() != receipt["output_sha256"][name]:
                raise ValueError(f"Prior Wessels release changed: {name}")
            receipts[name] = receipt["output_sha256"][name]
    pooled = pd.read_csv(location / "pair-program-decisions.csv.gz", float_precision="round_trip")
    events = pooled.loc[pooled.stable_8_of_10].sort_values(["pair_id", "program_id"])
    if (len(events) != 4 or set(events.pair_id) != {"MED16+MED24", "MED22+MED24"}
            or not events.confirmed.all() or not events.order_eligible.all()):
        raise ValueError("The four frozen stable Wessels responses do not match the follow-up.")
    ordered = pd.read_csv(location / "guide-order-residuals.csv.gz", float_precision="round_trip")
    ordered = ordered.merge(events[["pair_id", "program_id"]], validate="many_to_one")
    pairs = pd.read_csv(location / "pair-support.csv")
    return events, ordered, pairs, receipts
