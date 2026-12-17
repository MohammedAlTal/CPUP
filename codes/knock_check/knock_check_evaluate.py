"""Compare the frozen Norman program ranks and signed links against Wessels knockdown."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .comparative_links import comparative_links
from .comparative_ranks import comparative_ranks
from .replication_inputs import replication_inputs


def main():
    """Recompute screen-relative cutoffs, rank repeated responses and test every prelisted link."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--measurement-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    measured = args.measurement_dir or args.root / "results/knockdown_replication"
    output = args.output_dir or args.root / "results/knockdown_replication"
    full, halves, orders, norman, links, hashes = replication_inputs(args.root, measured)
    ranks, decisions, cutoffs = comparative_ranks(full, halves, orders, norman)
    comparisons, evidence, reliability = comparative_links(halves, orders, links)
    labels = norman.set_index("program_id").endpoint_label
    comparisons.insert(2, "program_a_label", comparisons.program_a.map(labels))
    comparisons.insert(3, "program_b_label", comparisons.program_b.map(labels))
    anchor = reliability.loc[reliability.seed.eq(4500)].pivot(
        index="program_id", columns="design", values="self_rho").add_suffix("_self_rho")
    ranks = ranks.join(anchor, on="program_id", validate="one_to_one")
    # Put the cross-screen comparison first and retain the sensitivity fields in the same table.
    front = ["wessels_rank", "norman_rank", "program_id", "endpoint_label", "wessels_confirmed", "wessels_eligible_pairs",
             "wessels_prevalence", "norman_confirmed", "norman_eligible_pairs", "norman_prevalence"]
    ranks = ranks[front + [col for col in ranks if col not in front]]
    tables = {"rank-comparison.csv": ranks, "link-comparison.csv": comparisons, "event-cutoffs.csv": cutoffs,
              "pair-program-decisions.csv.gz": decisions, "link-correlations.csv.gz": evidence,
              "program-self-correlations.csv": reliability}
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp)
        for name, table in tables.items():
            compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
            table.to_csv(stage/name, index=False, float_format="%.17g", compression=compression)
        manifest = {"protocol_commit": "173f5ff5c72077d68a0d0719edf6e504d6d66055",
                    "input_sha256": hashes, "primary_pairs": 136, "guide_order_pairs": 86, "programs": len(ranks),
                    "nominated_responses": int(ranks.wessels_candidates.sum()),
                    "repeated_responses": int(ranks.wessels_confirmed.sum()),
                    "links_tested": len(comparisons), "links_repeated": int(comparisons.wessels_repeated.sum()),
                    "output_sha256": {name: sha256((stage/name).read_bytes()).hexdigest() for name in tables}}
        (stage/"evaluation-manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*tables, "evaluation-manifest.json"]:
            (stage/name).replace(output/name)
    print(f"{manifest['repeated_responses']} repeated Wessels responses; "
          f"{manifest['links_repeated']} of {len(comparisons)} frozen links repeated.")


if __name__ == "__main__":
    main()
