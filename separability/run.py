"""Recompute all V7B evidence offline. Default verifies the snapshot in a temporary directory."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from io_utils import ROOT
import bounds
import contracts
import conventional
import experiments
import figures
import height
import powers
import rank
import readout
import replay
import small

HERE = ROOT / "separability"


def run(dest):
    out = dest / "results"
    out.mkdir(parents=True)
    for func in (bounds.run, small.exhaustive, powers.run, experiments.run, conventional.run,
                 rank.run, contracts.run, height.run, readout.run, replay.replay):
        result = func(out)
        print(func.__module__, result, flush=True)
    figures.draw(out, dest)
    assert "torch" not in sys.modules


def verify(dest):
    expected = set(f.name for f in (HERE / "results").iterdir() if f.is_file())
    generated = set(f.name for f in (dest / "results").iterdir() if f.is_file())
    assert expected == generated, (expected-generated, generated-expected)
    for file in dest.rglob("*"):
        if file.is_file():
            name = file.relative_to(dest)
            if file.read_bytes() != (HERE / name).read_bytes():
                raise AssertionError("Replay differs from snapshot in "+str(name))
    print("All", len(expected), "data files and both figures matched.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write new results below a new directory")
    parser.add_argument("--ui", action="store_true", help="Also run the optional Node calculator test")
    args = parser.parse_args()
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=False)
        run(args.out)
    else:
        with TemporaryDirectory() as temporary:
            run(Path(temporary))
            verify(Path(temporary))
    if args.ui:
        subprocess.run(["node", str(HERE / "check_ui.mjs")], check=True)
