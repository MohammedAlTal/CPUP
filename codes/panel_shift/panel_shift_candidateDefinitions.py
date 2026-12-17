"""Intersect the two manual dictionaries by exact program and source gene symbol."""
import csv
from pathlib import Path


def candidate_definitions(source: Path) -> list[dict]:
    """Read the manual membership and annotations and align positive marker sets across screens."""
    groups = {"norman": {}, "wessels": {}}
    with source.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["family"] == "A_manual" and row["dataset"] in groups:
                programs = groups[row["dataset"]]
                if row["program"] in programs:
                    raise ValueError(f"Duplicate {row['dataset']} definition for {row['program']}")
                programs[row["program"]] = row
    output = []
    for program in sorted(groups["norman"].keys() & groups["wessels"].keys()):
        item = {"program_id": program, "program_name": program.replace("_", " ")}
        marker_sets = []
        for dataset, source_programs in groups.items():
            row = source_programs[program]
            genes = [g.strip() for g in row["genes"].split(";") if g.strip()]
            if len(set(genes)) != int(row["n_genes"]) or len(genes) != len(set(genes)):
                raise ValueError(f"Inconsistent {dataset} marker count for {program}")
            marker_sets.append(set(genes))
            item.update({f"{dataset}_source_markers": "|".join(sorted(genes)),
                         f"{dataset}_source_n": len(genes), f"{dataset}_source_reference": row["source"],
                         f"{dataset}_legacy_gene_flags": row["flagged_poor_fit"].replace(";", "|")})
        common = marker_sets[0] & marker_sets[1]
        item.update(shared_markers="|".join(sorted(common)), shared_candidate_n=len(common),
                    identical_source_sets=marker_sets[0] == marker_sets[1], marker_weight="equal_positive")
        output.append(item)
    if not output:
        raise ValueError("No shared manual definitions found")
    return output
