"""Read the authors' two RDS files and save compact, replayable program measurements."""
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


def freeze_program_profiles(root, archive_dir, destination):
    """Verify archive identities and project all methods using identical program memberships."""
    root = Path(root)
    archive_dir = Path(archive_dir)
    destination = Path(destination)
    filenames = ("double_perturbation_results_predictions.RDS", "double_perturbation_results_parameters.RDS")
    receipt = json.loads((root / "stats/bench_score/bench_score_archiveAudit.json").read_text())
    for name in filenames:
        with (archive_dir / name).open("rb") as source:
            if hashlib.file_digest(source, "sha256").hexdigest() != receipt["original_sha256"][name]:
                raise ValueError(f"Archive checksum mismatch: {name}")
    frozen = root / "stats/panel_fixed"
    panel = pd.read_csv(frozen / "panel_fixed_endpoints.csv").query("role == 'primary'")
    markers = pd.read_csv(frozen / "panel_fixed_markers.csv").merge(
        panel[["program_id", "marker_count"]], on="program_id", validate="many_to_one"
    )
    if len(panel) != 32 or markers.duplicated(["program_id", "norman_symbol"]).any():
        raise ValueError("Expected the 32 frozen primary panels with unique marker symbols within each.")
    sizes = markers.groupby("program_id").size()
    if not sizes.eq(panel.set_index("program_id").marker_count).all():
        raise ValueError("Frozen marker counts and memberships differ.")
    with TemporaryDirectory(dir=destination.parent) as temporary:
        stage = Path(temporary)
        aliases = pd.read_csv(root / "stats/bench_score/bench_score_programAliases.csv")
        if aliases.stable_gene_id.duplicated().any() or aliases.approved_symbol.duplicated().any():
            raise ValueError("Approved HGNC names must map to distinct Ensembl IDs.")
        if not all(row.norman_symbol in row.previous_symbols.split("|") for row in aliases.itertuples()):
            raise ValueError("Every alias must be a documented HGNC previous symbol for the same stable gene.")
        inputs = markers[["program_id", "norman_symbol", "stable_gene_id"]].merge(
            aliases, on=["norman_symbol", "stable_gene_id"], how="left", validate="many_to_one")
        inputs.to_csv(stage / "input.tsv", sep="\t", index=False)
        subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("bench_score_projectProgramProfiles.R")),
                        *(str(archive_dir / name) for name in filenames), str(stage / "input.tsv"), str(stage)], check=True)
        programs = (stage / "programs.txt").read_text().splitlines()
        marker_rows = pd.read_csv(stage / "markers.tsv", sep="\t")
        data = {"programs": np.array(programs), "marker_program": marker_rows.program_id.to_numpy(dtype=str),
                "marker_symbol": marker_rows.norman_symbol.to_numpy(dtype=str),
                "marker_id": marker_rows.stable_gene_id.to_numpy(dtype=str),
                "archive_symbol": marker_rows.archive_symbol.fillna("").to_numpy(dtype=str),
                "match_type": marker_rows.match_type.to_numpy(dtype=str),
                "training_signal": marker_rows.training_signal.to_numpy(dtype=bool),
                "nonzero_truth": marker_rows.nonzero_truth.to_numpy(dtype=bool),
                "variable_anywhere": marker_rows.variable_anywhere.to_numpy(dtype=bool),
                "in_archive": marker_rows.measured.to_numpy(dtype=bool)}
        for seed in range(1, 6):
            split = pd.read_csv(stage / f"{seed}.tsv", sep="\t")
            data[f"{seed}_condition"] = split.perturbation.to_numpy(dtype=str)
            data[f"{seed}_role"] = split.role.to_numpy(dtype=str)
        for file in stage.glob("*.bin"):
            data[file.stem.replace("-", "_")] = np.fromfile(file, dtype="<f8").reshape(-1, len(programs))
        stored = stage / "programs.npz"
        np.savez_compressed(stored, **data)
        stored.replace(destination)
