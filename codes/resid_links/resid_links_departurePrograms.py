import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

PROGRAMS = {
    "glycolytic_enzymes": "Glycolysis",
    "cytosolic_ribosomal_proteins": "Ribosomal proteins",
    "translation_initiation_elongation": "Translation factors",
    "oxphos_complex_I": "Complex I",
    "oxphos_complex_III_IV_V": "Complexes III/IV",
    "proteasome_core": "Proteasome",
    "spliceosome_core": "Spliceosome",
    "heat_shock_response_hsf1": "Chaperones",
}


def departure_programs(root: Path, data: dict, refresh=False):
    """Intersect manual lists and the two measured universes before using any query outcomes."""
    dest = root / "data/program-panels/residual-networks/manual.json"
    if refresh:
        source = root / "data/csv/ALL_panels_validated.csv"
        table = pd.read_csv(source, usecols=["dataset", "family", "program", "genes"])
        table = table.loc[table.family.eq("A_manual")]
        lists = {screen: dict(zip(part.program, part.genes.str.split(";"), strict=True))
                 for screen, part in table.groupby("dataset") if screen in ("norman", "wessels")}
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(json.dumps(dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                                        lists=lists), indent=2, sort_keys=True)+"\n")
    lists = json.loads(dest.read_text())["lists"]
    genes = {k: set(d["genes"]) for k, d in data.items()}
    common = set.intersection(*genes.values()) - set.union(*(set(d["targets"]) for d in data.values()))
    rows, selected = [], {}
    for key in sorted(lists["norman"].keys() | lists["wessels"].keys()):
        a, b = [set(lists[s].get(key, [])) for s in ("norman","wessels")]
        markers = sorted((a & b & common) - ({"NDUFA4"} if key == "oxphos_complex_I" else set()))
        if len(markers) < 6:
            reason = "Fewer than six matched genes"
        elif len(markers) < .40*max(len(a),len(b)):
            reason = "Below 40% of a source list"
        elif key == "myc_targets_core":
            reason = "Overlaps glycolysis and chaperones"
        else:
            reason = "Included"
            selected[key] = markers
        rows.append(dict(program=key, norman_source=len(a), wessels_source=len(b),
                         norman_present=len(a & genes["Norman"]), wessels_present=len(b & genes["Wessels"]),
                         shared=len(markers), decision=reason, matched_genes=";".join(markers)))
    if set(selected) != set(PROGRAMS) or sum(map(len,selected.values())) != len(set.union(*map(set,selected.values()))):
        raise ValueError("Matched programs changed or overlap.")
    symbols = np.array(sorted(common))
    groups = [pd.Index(symbols).get_indexer(selected[key]) for key in PROGRAMS]
    if len(symbols) != 628 or min(map(np.min,groups)) < 0:
        raise ValueError("Unexpected shared non-target universe.")
    return symbols, groups, pd.DataFrame(rows)
