"""
export.py
=========

Write designed MSP primer pairs out to CSV.
"""

import csv
from pathlib import Path

from .primer_design import MspPrimerPair


def pairs_to_csv(pairs: list[MspPrimerPair], out_path: str | Path) -> Path:
    out_path = Path(out_path)
    if not pairs:
        Path(out_path).write_text("")
        return out_path

    rows = [p.summary_row() for p in pairs]
    fieldnames = list(rows[0].keys())

    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    return out_path
