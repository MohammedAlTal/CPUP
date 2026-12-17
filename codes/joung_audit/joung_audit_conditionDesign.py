import re


def condition_design(label: str) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Parse isoform-specific ORF identifiers and remove fluorescent controls from target counts."""
    elements = tuple(sorted(part.strip() for part in label.split(",")))
    targets = []
    for element in elements:
        if not element:
            raise ValueError(f"Empty ORF in condition label {label!r}")
        symbol = element.split("-", maxsplit=1)[-1]
        if re.fullmatch(r"(?:e?gfp|mcherry)", symbol, re.IGNORECASE) is None:
            targets.append(element)
    return elements, tuple(targets)
