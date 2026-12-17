from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory


def save_comparison(output, tables, counts, protocol_commit, program, receipts):
    """Write the score tables with a receipt of their frozen inputs and output digests."""
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as temp:
        stage = Path(temp)
        for name, table in tables.items():
            table.to_csv(stage / name, index=False, float_format="%.17g")
        receipt = {"protocol_commit": protocol_commit, "program_id": program,
                   "input_sha256": receipts, "counts": counts,
                   "output_sha256": {name: sha256((stage / name).read_bytes()).hexdigest() for name in tables}}
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
        for name in [*tables, "manifest.json"]:
            (stage / name).replace(output / name)
