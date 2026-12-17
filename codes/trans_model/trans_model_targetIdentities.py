import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def target_identities(root):
    """Resolve every source single target to a stable ID using the joint control catalog and four legacy names."""
    results = root / "results"
    genes = pd.read_csv(results / "family_inputs/control-genes.csv", keep_default_na=False)
    legacy = {"C3orf72": ("FOXL2NB", 401089), "C19orf26": ("CBARP", 255057),
              "VPRBP": ("DCAF1", 9730), "KIAA1804": ("MAP3K21", 84451)}
    records = []
    for screen in ("norman", "wessels"):
        with np.load(results / "cross_panel_inputs" / f"{screen}.npz", allow_pickle=False) as store:
            singles = store["targets"]
            paired = set(store["target_a"]) | set(store["target_b"])
        for name in singles:
            approved, gene = legacy.get(name, (name, None))
            matched = genes.norman_symbol.eq(approved) | genes.wessels_symbol.eq(approved)
            identifiers = genes.loc[matched, "stable_gene_id"].unique()
            if len(identifiers) != 1:
                raise ValueError(f"Ambiguous gene identity for {name}: {list(identifiers)}")
            records.append(dict(screen=screen, target=name, resolved_symbol=approved,
                                stable_gene_id=identifiers[0], in_development_pairs=name in paired,
                                alias_source=f"https://www.ncbi.nlm.nih.gov/gene/{gene}" if gene else ""))
    return pd.DataFrame(records).sort_values(["screen", "target"], ignore_index=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=target_identities.__doc__)
    cli.add_argument("--root", type=Path, default=Path.cwd())
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    path = args.output or args.root / "results/screen_transfer_models/target-identities.csv"
    path.parent.mkdir(exist_ok=True, parents=True)
    target_identities(args.root).to_csv(path, index=False)
