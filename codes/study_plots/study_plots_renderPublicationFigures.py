import hashlib
import json
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib as mpl
from matplotlib.backends.backend_pdf import PdfPages

from .ensemble_display import PRIMARY_PROGRAMS
from .plot_publication_pair_forecasts import plot_publication_pair_forecasts
from .plot_publication_pair_relationships import plot_publication_pair_relationships
from .plot_publication_program_networks import plot_publication_program_networks
from .plot_publication_program_profile import plot_publication_program_profile


# Fingerprints of the source tables in the reviewed v1 and representation releases.
SOURCE_HASHES = {
    "results/v1_test/model-metrics.csv": "b72d45c1a1bf4a398692e73a1eeb5c2df6479123bf47107653f9bd339e8eb79f",
    "results/v1_test/paired-comparisons.csv": "bbd3ae6b51028bbda4a5e4ec7fec623868835d9523936d43f79244fc7b4dee5e",
    "results/v1_freeze/development/paired-comparisons.csv": "310c9bd88e479a53f4b81cce84673351cb62495c7cf6b55702337288acdf3c4e",
    "results/v1_freeze/weights.csv": "1ca2e29c0e6983dae18a26d64d476e48f06e81fa231544807280e09724a88f3a",
    "results/v1_test/predictions-and-outcomes.csv": "bdd976677496737ce52c3af210eac642c293ddda2cb64b0d4c44f60227e6ee76",
    "results/v1_test/program-relationships.csv": "b5d298f5cb109ae8ba5f6280eed94d6dff1d12708f28e860f5cc0e62b2c696e9",
    "results/scgpt/program-relationships.csv": "429eff6bc333b8b16b1f65d502274788cf3f7d8d2c4dc6bb2e69ba7f3d5a29f1",
    "results/scgpt/target-shifts.csv": "14f3508dae396e05e471d8aec0aa6889fa3d8cec759ff496e42e24a33ea63cfc",
    "results/scgpt/program-metrics.csv": "a84231bc899961efd19385eba2f842529cf8e5330bd9dab103784b447dd16be5",
}


def render_publication_figures(root: Path, output_dir: Path) -> Path:
    """Verify the archived tables and export seven figures as print, screen and editable artwork."""
    root, output_dir = Path(root), Path(output_dir)
    for relative, digest in SOURCE_HASHES.items():
        if hashlib.sha256((root / relative).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Table differs from the reviewed release: {relative}")
    forecast_tables = ["results/v1_test/model-metrics.csv", "results/v1_test/paired-comparisons.csv",
                       "results/v1_freeze/development/paired-comparisons.csv", "results/v1_freeze/weights.csv"]
    pair_tables = ["results/v1_test/predictions-and-outcomes.csv", "results/v1_test/program-relationships.csv"]
    network_table = "results/scgpt/program-relationships.csv"
    profile_tables = [network_table, "results/scgpt/target-shifts.csv", "results/scgpt/program-metrics.csv"]
    jobs = [
        ("pair-forecasts", plot_publication_pair_forecasts, (root,), forecast_tables),
        ("pair-relationships", plot_publication_pair_relationships, (root,), pair_tables),
        ("representation-networks", plot_publication_program_networks, (root,), [network_table]),
    ]
    jobs.extend((panel.replace("_", "-"), plot_publication_program_profile, (root, panel), profile_tables)
                for panel in PRIMARY_PROGRAMS)
    output_dir.mkdir(parents=True, exist_ok=True)
    style = {"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none",
             "svg.hashsalt": "cdse-publication-figures", "savefig.facecolor": "white"}
    meta = {"Title": "RNA program responses in Norman K562 cells", "Creator": "CDSE",
            "CreationDate": None, "ModDate": None}
    with TemporaryDirectory(dir=output_dir) as temporary, mpl.rc_context(style):
        stage = Path(temporary)
        pages = []
        with PdfPages(stage / "figure-atlas.pdf", metadata=meta) as atlas:
            for page, (name, draw, args, sources) in enumerate(jobs, start=1):
                figure = draw(*args)
                atlas.savefig(figure, dpi=400)
                figure.savefig(stage / f"{name}.png", dpi=400, metadata={"Software": "CDSE"})
                figure.savefig(stage / f"{name}.svg", metadata={"Creator": "CDSE", "Date": None})
                pages.append({"page": page, "figure": name, "source_tables": sources})
                figure.clear()
        hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(stage.iterdir())}
        manifest = {"pages": pages, "source_sha256": SOURCE_HASHES, "sha256": hashes, "png_dpi": 400,
                    "packages": {k: version(k) for k in ("numpy", "pandas", "matplotlib")}}
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        for name in [*hashes, "manifest.json"]:
            (stage / name).replace(output_dir / name)
    return output_dir / "manifest.json"
