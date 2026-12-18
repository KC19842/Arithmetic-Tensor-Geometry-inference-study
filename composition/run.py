"""Reproduce all V11 results in a fresh directory using the V9 trace records."""
import argparse
import tempfile
from pathlib import Path
import exponents
from io_utils import summary
import codec
import lower
import graphics
import verify_composition
import traces

HERE=Path(__file__).resolve().parent


def export(dest):
    out=dest/"results"
    a=exponents.search(out)
    data=dict(search=a,density=exponents.density(out),precision=exponents.scaling(out),
              ranks=lower.study(out),block_inputs=codec.checks(out),cpu=codec.vectors(out))
    print("Checked",a["tuples"],"exponent sets and",data["block_inputs"],"short input blocks",flush=True)
    main=traces.audit(out)
    second=verify_composition.replay(out)
    assert main["same_price_at_10"]==second["same_price_at_10"]
    assert main["changed_orders"]==0 and main["plans"]==10*second["cases"]
    data.update(trace=main,replication=second)
    summary(out/"summary.json",data)
    graphics.draw(out,dest/"precision.svg")
    print("Verified the source cut on",main["plans"],"plans and",second["pair_signs"],"pair signs",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,help="Write regenerated results under a new directory")
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        export(args.out)
        return
    with tempfile.TemporaryDirectory() as folder:
        dest=Path(folder)
        export(dest)
        expected=[p.relative_to(HERE) for p in (HERE/"results").glob("*")]+[Path("precision.svg")]
        files=sorted(f.relative_to(dest) for f in dest.rglob("*") if f.is_file())
        assert files==sorted(expected)
        for f in files:
            assert (dest/f).read_bytes()==(HERE/f).read_bytes(),f
        print("V11 verified",len(files),"files byte for byte.")


if __name__=="__main__":
    main()
