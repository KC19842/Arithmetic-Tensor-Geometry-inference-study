"""Rebuild V14 results, check the two substudies and compare the frozen evidence."""
from pathlib import Path
import argparse
import subprocess
import sys
import tempfile
import panel
import independent
import cap
import learned
import charts
from io_utils import summary

HERE=Path(__file__).resolve().parent


def export(root):
    out=root/"results"
    p=panel.run(out)
    checks=independent.verify(out)
    print("Independent panel checks",checks,flush=True)
    for mode in ("price","mixed"):
        final=next(r for r in p["methods"] if r["mode"]==mode and r["method"]=="centers")
        assert checks[mode]==final["preserved"]==final["resolved"]
        assert checks[mode+"_new"]==p["outcomes"][mode+"_preserved"]
        assert checks[mode+"_open_winners"]==final["open_winners"]
    scores=learned.run(out)
    print("Learned score checks",scores,flush=True)
    widths=cap.run(out)
    print("Coefficient caps",widths,flush=True)
    summary(out/"summary.json",dict(panel=p,independent=checks,scores=scores,caps=widths))
    charts.draw(root)


def main():
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Export new panel, cap, score and chart files to a fresh directory")
    args=parser.parse_args()
    for study in ("joint","operations"):
        subprocess.run([sys.executable,"-B",str(HERE/study/"run.py")],check=True,cwd=HERE.parent)
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        export(args.out)
        return
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        export(root)
        expected=[p.relative_to(HERE) for p in (HERE/"results").glob("*")]+[Path("comparison.svg"),Path("dependencies.svg")]
        files=sorted(f.relative_to(root) for f in root.rglob("*") if f.is_file())
        assert files==sorted(expected)
        for f in files:
            assert (root/f).read_bytes()==(HERE/f).read_bytes(),f
    print("V14 study and both substudies verified.",flush=True)


if __name__=="__main__":
    main()
