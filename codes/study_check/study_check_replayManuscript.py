"""Rebuild the registered manuscript figures and record evidence from a clean checkout."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from PIL import Image

from .record_input_reads import record_input_reads
from .replay_environment import replay_environment


def replay_manuscript(root, receipt, *, course_submission=False):
    """Recompute five figures from registered inputs, verify their pixels and save a release receipt."""
    root, receipt = Path(root).resolve(), Path(receipt).resolve()
    project_source = root / "src" / "cdse_panel"
    if not Path(__file__).resolve().is_relative_to(project_source) or receipt.is_relative_to(root):
        raise ValueError("Run the checkout's Python sources and write the receipt outside that checkout.")
    if course_submission:
        from .verify_submission_files import verify_submission_files
        provenance = verify_submission_files(root)
    else:
        status = subprocess.check_output(["git", "-C", root, "status", "--porcelain"], text=True)
        if status.strip():
            raise ValueError("The checkout must be clean. Use a fresh local clone.")
        commit = subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip()
        provenance = {"git_commit": commit, "clean_checkout": True}
    input_reads = record_input_reads(root)
    from .replay_historical import replay_historical
    from .replay_selection import replay_selection
    from .replay_events import replay_events
    from .replay_cross_panel import replay_cross_panel
    from .replay_mediator import replay_mediator
    from .replay_published import replay_published

    tasks = [
        ("original_forecasts", replay_historical, "pair-forecasts.png", "publication/pair-forecasts.png"),
        ("whole_target", replay_selection, "wessels/review/figures/norman-wessels-gene-selection.png",
         "wessels_selection_review/figures/norman-wessels-gene-selection.png"),
        ("program_events", replay_events, "figures/program-event-recovery.png",
         "program_event_forecasts/figures/program-event-recovery.png"),
        ("measured_panel", replay_cross_panel, "figures/measured-panel-gain.png",
         "cross_panel_review/figures/measured-panel-gain.png"),
        ("mediator", replay_mediator, "figures/guide-order-markers.png",
         "mediator_followup/figures/guide-order-markers.png"),
    ]
    records = {}
    with TemporaryDirectory(prefix="cdse-manuscript-replay-") as directory:
        for name, run, regenerated, reference in tasks:
            work = Path(directory) / name
            work.mkdir()
            numbers = run(root, work)
            rebuilt = work / regenerated
            source = root / "results" / reference
            with Image.open(source) as archived, Image.open(rebuilt) as rendered:
                a = archived.convert("RGBA")
                b = rendered.convert("RGBA")
                pixel_hash = hashlib.sha256(b.tobytes()).hexdigest()
                if a.size != b.size or hashlib.sha256(a.tobytes()).hexdigest() != pixel_hash:
                    raise ValueError(f"Regenerated figure differs from the archived pixels: {reference}")
            records[name] = {"figure": f"results/{reference}", "width_height": list(b.size),
                             "rgba_sha256": pixel_hash, "regenerated_png_sha256": hashlib.sha256(rebuilt.read_bytes()).hexdigest(),
                             "numerical_checks": numbers}
            print(f"Verified {name}", flush=True)
    benchmark = replay_published(root)
    data_hashes = {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in sorted(input_reads)}
    code = set()
    for module in tuple(sys.modules.values()):
        source = getattr(module, "__file__", None)
        if source and Path(source).resolve().is_relative_to(project_source):
            code.add(Path(source).resolve().relative_to(root).as_posix())
    source_hashes = {name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in sorted(code)}
    result = {**provenance, "runtime": replay_environment(),
              "input_and_reference_sha256": data_hashes, "loaded_project_source_sha256": source_hashes,
              "main_figures": records, "supplementary_benchmarks": benchmark}
    receipt.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=receipt.parent) as staging:
        temporary = Path(staging) / "receipt.json"
        temporary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        temporary.replace(receipt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--course-submission", action="store_true",
                        help="Verify the extracted Courseworks file manifest in place of a Git checkout.")
    args = parser.parse_args()
    replay_manuscript(args.root, args.receipt, course_submission=args.course_submission)
