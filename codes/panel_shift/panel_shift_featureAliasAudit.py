"""Inspect same-Ensembl-ID candidates among unequal source symbols, separately from scoring."""
import argparse
import csv
from pathlib import Path
import gzip
from collections import defaultdict
import h5py
from .wessels_feature_axis import wessels_feature_axis
from .write_records import write_records


def main() -> None:
    """Find unambiguous feature-ID matches among both programs' unmatched source symbols."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--definitions", type=Path, default=Path("results/shared_program_definitions/definitions.csv"))
    parser.add_argument("--norman-features", type=Path, default=Path.home()/"Library/Caches/cdse/GSE133344/GSE133344_filtered_genes.tsv.gz")
    parser.add_argument("--wessels-h5ad", type=Path, default=Path("data/h5ad/WesselsSatija2023.h5ad"))
    parser.add_argument("--wessels-archive", type=Path, default=Path.home()/"Library/Caches/cdse/GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz")
    parser.add_argument("--output", type=Path, default=Path("results/shared_program_definitions/candidate-aliases.csv"))
    args = parser.parse_args()
    by_symbol = {"norman": defaultdict(set), "wessels": defaultdict(set)}
    with gzip.open(args.norman_features, "rt") as stream:
        for eid, gene in csv.reader(stream, delimiter="\t"):
            if eid.startswith("ENSG"):
                by_symbol["norman"][gene].add(eid)
    with h5py.File(args.wessels_h5ad, "r") as handle:
        for eid, gene in wessels_feature_axis(handle, args.wessels_archive).itertuples(index=False, name=None):
            by_symbol["wessels"][gene].add(eid)
    out = []
    with args.definitions.open() as stream:
        for row in csv.DictReader(stream):
            norman = set(row["norman_source_markers"].split("|"))
            wessels = set(row["wessels_source_markers"].split("|"))
            for ng in sorted(norman - wessels):
                norman_ids = by_symbol["norman"].get(ng, set())
                if len(norman_ids) != 1:
                    continue
                for wg in sorted(wessels - norman):
                    if norman_ids == by_symbol["wessels"].get(wg, set()):
                        out.append({"program_id":row["program_id"], "norman_symbol":ng, "wessels_symbol":wg,
                                    "ensembl_id":next(iter(norman_ids)), "evidence":"exact unique ID in both source feature axes",
                                    "status":"candidate for future redefinition; excluded from this score"})
    write_records(args.output, out)


if __name__ == "__main__":
    main()
