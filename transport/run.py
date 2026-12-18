"""Reproduce the integer channel bounds and every CPU codec check."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import bounds
import checks
import grouped
import independent
import figure

HERE = Path(__file__).resolve().parent


def run(dest):
    out = dest / "results"
    out.mkdir(parents=True)
    rows, count = bounds.enumerate_bounds(out)
    stats = dict(width_multisets=count)
    stats.update(checks.verify_transports(out, rows))
    stats.update(grouped.run(out))
    stats.update(independent.run(out))
    (out / "checks.json").write_text(json.dumps(stats, indent=2)+"\n", encoding="utf8", newline="\n")
    figure.draw(dest)
    for row in rows:
        print(row["scheme"], row["channels"], "channels, bit range",
              (row["any_energy_lower"], row["upper"]), "minimum words", row["min_words"])
    print(stats)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, help="Write a fresh copy under an unused directory")
    args = ap.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        run(args.out)
    else:
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            run(root)
            a = {p.name for p in (HERE / "results").iterdir() if p.is_file()}
            b = {p.name for p in (root / "results").iterdir() if p.is_file()}
            assert a == b, (a-b, b-a)
            for p in root.rglob("*"):
                if p.is_file():
                    assert (HERE/p.relative_to(root)).read_bytes() == p.read_bytes(), p
        print("Channel storage study verified.")
