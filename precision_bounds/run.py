"""Recompute the V12 certificates, examples and figures."""
from pathlib import Path
import argparse
import tempfile
import limits
from io_utils import save, summary
import graphics
import integer_verify
import matrix_check
import bridge

HERE=Path(__file__).resolve().parent


def export(dest):
    out=dest/"results"
    limits_data=limits.compute(out)
    integers=integer_verify.verify()
    save(out/"integer_bounds.csv",integers)
    for record,cert in zip(limits_data,integers,strict=True):
        assert record["labels"]==cert["labels"]
        assert record["minor"]==cert["excluded_through"]+1
        assert record["square"]==cert["square_excluded_through"]+1
    print("Rational and analytic lower limits agree for all seven cases",flush=True)
    examples=bridge.verify_panel(out)
    small=bridge.verify_digits(out)
    exact=bridge.sweep(out)
    print("Both archived decision thresholds reproduced",flush=True)
    counts=matrix_check.run(out)
    summary(out/"summary.json",dict(limits=limits_data, matrices=counts, cases=examples,
            short_blocks=small,exact_rank_thresholds=exact))
    graphics.draw(out,dest/"limits.svg")
    print("Verified",counts["tested"],"matrices and",counts["minors"],"bordered determinants",flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,help="Regenerate under a new directory")
    args=p.parse_args()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        export(args.out)
        return
    with tempfile.TemporaryDirectory() as folder:
        dest=Path(folder)
        export(dest)
        expected=[p.relative_to(HERE) for p in (HERE/"results").glob("*")]+[Path("limits.svg")]
        created=sorted(f.relative_to(dest) for f in dest.rglob("*") if f.is_file())
        assert created==sorted(expected)
        for f in created:
            assert (dest/f).read_bytes()==(HERE/f).read_bytes(),f
        print("V12 verified",len(created),"files byte for byte.")


if __name__=="__main__":
    main()
