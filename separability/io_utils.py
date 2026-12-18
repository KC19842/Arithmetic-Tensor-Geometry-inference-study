"""Small, deterministic CSV/JSON writers for the CPU experiments."""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def save(path, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf8", newline="") as f:
        c = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        c.writeheader()
        c.writerows(rows)


def summary(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n")
