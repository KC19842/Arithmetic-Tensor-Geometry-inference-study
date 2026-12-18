"""Replay the studies present in this snapshot without CUDA, internet or MNIST images."""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import csv

ROOT=Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run([sys.executable,"-B",*args],cwd=ROOT,check=True)


def snapshot():
    manifest=ROOT/"SHA256SUMS.txt"
    for line in manifest.read_text(encoding="utf8").splitlines():
        h,path=line.split("  ",1)
        file=ROOT/path
        if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest()!=h:
            raise ValueError("File mismatch "+path)


def main():
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuda",action="store_true",help="Also run the CUDA selector tests")
    parser.add_argument("--legacy",action="store_true",help="Also run the independent earlier verification scripts")
    a=parser.parse_args()
    snapshot()
    with (ROOT/"phase2/memory.csv").open(encoding="utf8") as f:
        values=list(csv.DictReader(f))
        assert len(values)==60 and all(float(r["us"])>0 for r in values)
        for s in (16384,4194304,134217728):
            assert sum(r["operation"]=="chain" and int(r["bytes"])==s for r in values)==15
    for branch in ("packing","planning"):
        if not (ROOT/branch).is_dir():
            continue
        if branch=="packing":
            for name in ("matching","report","symmetry","adaptive"):
                run(f"packing/{name}.py","--verify")
            run("phase2/targets.py",branch,"--fold","--verify")
        else:
            for name in ("report","confirm","sensitivity","cache_model","live_report"):
                run(f"planning/{name}.py","--verify")
        run("phase2/targets.py",branch,"--verify")
        for bits in ("64","32"):
            run("phase2/neural.py",branch,"--bits",bits,"--verify")
        run("phase2/overview.py",branch,"--verify")
        for file in (ROOT/branch).rglob("compiler*.txt"):
            text=file.read_text(encoding="utf8")
            spills=re.findall(r"(\d+) bytes spill stores, (\d+) bytes spill loads",text)
            assert spills and all(a==b=="0" for a,b in spills),file
    run("phase2/check_selector.py",*(["--cuda"] if a.cuda else []))
    if a.legacy:
        for f in ("scores/verify.py","majority/verify.py","retrieval/verify.py","calibration/verify_release.py",
                  "validate_results.py","check_tables.py"):
            run(f)
    snapshot()
    print("Snapshot evidence passed. Measured elapsed times require actual hardware.")


if __name__=="__main__":
    main()
