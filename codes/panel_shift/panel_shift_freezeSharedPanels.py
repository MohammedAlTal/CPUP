"""Freeze biologically interpretable Norman–Wessels marker sets using stable IDs and S-control RNA."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from .freeze_control_evidence import freeze_control_evidence
from .gene_decision import gene_decision


def main():
    """Apply prespecified membership and role decisions and publish a checksummed endpoint registry."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--wessels-archive", type=Path, default=Path.home() / "Library/Caches/cdse/GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    root = args.root
    source = root / "data/program-panels/shared-manual-v2"
    output = args.output_dir or root / "results/shared_panel_freeze"
    output.mkdir(parents=True, exist_ok=True)
    inputs = [root / "results/shared_programs/review-table.csv", source / "biological-decisions.csv",
              root / "results/shared_program_definitions/candidate-aliases.csv", source / "alias-evidence.csv"]
    review, decisions, aliases, evidence = [pd.read_csv(path, keep_default_na=False) for path in inputs]
    if decisions.program_id.duplicated().any() or set(decisions.source_program) != set(review.program_id):
        raise ValueError("Each original endpoint requires a documented disposition.")
    aliases = aliases.merge(evidence, left_on=["ensembl_id", "norman_symbol", "wessels_symbol"],
                            right_on=["stable_gene_id", "norman_symbol", "approved_symbol"], validate="1:1", how="left")
    if len(aliases) != 18 or not aliases.previous_symbol_verified.eq(True).all() or aliases.complex_v_subunit.sum() != 15:
        raise ValueError("Stable ID or approved and previous symbol evidence changed.")
    symbols = set(review.eligible_markers.str.split("|", regex=False).explode())
    qc = freeze_control_evidence(root, args.wessels_archive, {
        dataset: symbols | set(aliases[f"{dataset}_symbol"]) for dataset in ("norman", "wessels")})
    controls = qc.set_index(["dataset", "gene"])
    retained = {}
    for symbol in sorted(symbols):
        records = {name: controls.loc[(name, symbol)].to_dict() | {"gene": symbol} for name in ("norman", "wessels")}
        stable = records["norman"]["feature_ids"]
        if gene_decision(records) or stable != records["wessels"]["feature_ids"] or not stable.startswith("ENSG"):
            raise ValueError(f"Previously eligible marker needs renewed feature or control review: {symbol}")
        retained[symbol] = (stable, symbol, symbol)
    alias_rows = []
    for a in aliases.itertuples():
        records, row = {}, {"source_program": a.program_id, "stable_gene_id": a.stable_gene_id,
                            "hgnc_id": a.hgnc_id, "norman_symbol": a.norman_symbol, "wessels_symbol": a.wessels_symbol,
                            "complex_v_subunit": a.complex_v_subunit}
        for name, symbol in [("norman", a.norman_symbol), ("wessels", a.wessels_symbol)]:
            rec = controls.loc[(name, symbol)].to_dict() | {"gene": symbol}
            records[name] = rec
            if rec["feature_ids"] != a.stable_gene_id:
                raise ValueError(f"Nonunique or mismatched alias {name}/{symbol}")
            for field in ("n_control_cells", "control_detection_fraction", "control_cpm", "is_screen_target"):
                row[f"{name}_{field}"] = rec[field]
        row["disposition"] = gene_decision(records) or "retained"
        alias_rows.append(row)
    audit = pd.DataFrame(alias_rows)
    output_rows, marker_rows = [], []
    for decision in decisions.itertuples(index=False):
        old = review.set_index("program_id").loc[decision.source_program]
        members = {} if decision.base == "aliases_only" else {
            g: retained[g] for g in old.eligible_markers.split("|")}
        removals = decision.remove_norman.split("|") if decision.remove_norman else []
        for symbol in removals:
            del members[symbol]
        if decision.add_aliases:
            for a in audit.loc[audit.source_program.eq(decision.source_program) & audit.disposition.eq("retained")].itertuples():
                members[a.norman_symbol] = (a.stable_gene_id, a.norman_symbol, a.wessels_symbol)
        role = decision.role
        if len(members) < 4 and role != "exclude":
            raise ValueError(f"{decision.program_id} missed its prespecified minimum.")
        if (role == "exclude" and len(members) >= 4) or len({v[0] for v in members.values()}) != len(members):
            raise ValueError(f"Unexpected membership {decision.program_id}")
        output_rows.append({"program_id": decision.program_id, "source_program": decision.source_program,
                            "endpoint_label": decision.endpoint_label, "role": role,
                            "marker_count": len(members) if role != "exclude" else 0,
                            "eligible_after_review": len(members), "freeze_reason": decision.freeze_reason,
                            "previous_priority": old.curation_priority, "previous_status": old.measurement_status,
                            "source_url": decision.source_url})
        if role != "exclude":
            for stable, ng, wg in sorted(members.values()):
                marker_rows.append({"program_id": decision.program_id, "stable_gene_id": stable, "norman_symbol": ng,
                                    "wessels_symbol": wg, "weight": 1 / len(members)})
    endpoints, markers = pd.DataFrame(output_rows), pd.DataFrame(marker_rows)
    np.testing.assert_allclose(markers.groupby("program_id").weight.sum(), 1, rtol=0, atol=1e-14)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        for filename, frame in [("endpoints.csv", endpoints), ("markers.csv", markers), ("alias-audit.csv", audit)]:
            frame.to_csv(stage / filename, index=False, float_format="%.16g")
        files = sorted(stage.iterdir())
        manifest = {"version": "shared-manual-v2", "source_programs": len(review), "screen_role": "S controls only",
                    "minimum_markers": 4, "minimum_control_detection": 0.05, "minimum_control_cpm": 1,
                    "role_counts": endpoints.role.value_counts().to_dict(),
                    "input_sha256": {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
                    "output_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}}
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for p in [*files, stage / "manifest.json"]:
            p.replace(output / p.name)


if __name__ == "__main__":
    main()
