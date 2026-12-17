"""Export the shared membership table from the two screens' manual dictionaries."""
import argparse
from pathlib import Path
from .candidate_definitions import candidate_definitions
from .write_records import write_records


def main() -> None:
    """Export the source-marker intersections before reading expression."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, default=Path("data/csv/ALL_panels_validated.csv"))
    parser.add_argument("--output", type=Path, default=Path("results/shared_program_definitions/definitions.csv"))
    args = parser.parse_args()
    write_records(args.output, candidate_definitions(args.registry))


if __name__ == "__main__":
    main()
