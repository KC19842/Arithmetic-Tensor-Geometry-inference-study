"""Regenerate V9 without compiling or launching device code."""
import argparse
import shutil
import tempfile
from pathlib import Path
import geometry
from io_utils import summary
import saved
import decisions
import all_budgets
import trace_inputs
import extra
import controls
import matching
import brute
import swap
import blocks
import display

HERE = Path(__file__).resolve().parent


def run(dest, cached):
    out = dest/"results"
    ids, partitions = geometry.catalog(out)
    assert (len(ids),partitions) == (529,12681)
    check = blocks.compare(out,ids)
    if cached:
        for f in ("histograms.csv","new_h7.csv","new_h8.csv","new_h9.csv","new_inputs.csv"):
            shutil.copyfile(HERE/"results"/f,out/f)
        old, new = saved.cases_from(out), extra.cached(out)
    else:
        old = trace_inputs.collect(out,ids)
        assert saved.cases_from(out) == old
        new = extra.collect(out,ids)
        assert extra.cached(out) == new
    jobs, totals = decisions.run(out,old)
    print("Certifying all integer correction limits on archived traces",flush=True)
    sweep = all_budgets.analyze(out,jobs)
    validation = brute.dense(out,old)
    print("Direct enumeration agreed at",validation["case_budgets"],"case budgets",flush=True)
    rows = controls.evaluate(out,{"archived":old,"new":new})
    matched = matching.compare(out,jobs,sweep["maximum"])
    info = dict(catalog=check, archived=len(old), additional=len(new), labels=16,
                b=26, q=26, budget_scan=sweep, independent=validation,
                full_budget=rows, matched=matched, swap=swap.study(out,ids),
                interior=swap.interior(out))
    summary(out/"summary.json",info)
    display.draw(out,dest/"budgets.svg")
    print("V9 checks passed for",len(old)+len(new),"workloads and the two single-swap inputs",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Generate a separate copy under a new path")
    parser.add_argument("--cached",action="store_true",help="Reuse the trace CSVs for the two main panels")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions when verifying the study")
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        run(args.out,args.cached)
        return
    with tempfile.TemporaryDirectory() as folder:
        base = Path(folder)
        run(base,args.cached)
        files = sorted(p.relative_to(base) for p in base.rglob("*") if p.is_file())
        expected = [p.relative_to(HERE) for p in (HERE/"results").glob("*")] + [Path("budgets.svg")]
        assert sorted(expected) == files
        for p in files:
            assert (base/p).read_bytes() == (HERE/p).read_bytes(), p
        print("Verified",len(files),"files byte for byte.")


if __name__ == "__main__":
    main()
