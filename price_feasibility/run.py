"""Rebuild V13 in a new directory or compare the full study byte for byte."""
from pathlib import Path
import argparse
import tempfile
import panels
import challenge
import crosscheck
import figure
import small
from io_utils import summary

HERE=Path(__file__).resolve().parent


def export(root):
    out=root/"results"
    stats=panels.audit(out)
    print("Certified one-site comparisons for",stats["workloads"],"workloads",flush=True)
    tests=small.run(out)
    switches=challenge.study(out)
    print("Checked",switches["tested"],"patterns and",switches["checked_plans"],"plans",flush=True)
    independent=crosscheck.verify(out)
    assert independent["pair_checks"]==2*stats["per_ranking"]
    assert independent["switches"]==switches["changes"]
    summary(out/"summary.json",dict(panels=stats,small=tests,search=switches,independent=independent))
    figure.draw(out,root/"switch.svg")
    print("Independent checks passed",independent,flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Write results under a new directory")
    args=parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        export(args.out)
        return
    with tempfile.TemporaryDirectory() as folder:
        dest=Path(folder)
        export(dest)
        expected=[p.relative_to(HERE) for p in (HERE/"results").glob("*")]+[Path("switch.svg")]
        created=sorted(f.relative_to(dest) for f in dest.rglob("*") if f.is_file())
        assert created==sorted(expected)
        for f in created:
            assert (dest/f).read_bytes()==(HERE/f).read_bytes(),f
        print("V13 verified",len(created),"files byte for byte.")


if __name__=="__main__":
    main()
