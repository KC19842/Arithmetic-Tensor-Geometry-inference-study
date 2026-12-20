"""Rebuild every V16 result locally. Python 3.10+ with no third-party imports by default."""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import sys

from evidence import ROOT,Source,require,digest,dump,BASE,CHECKOUT,SHA_MANIFEST
from geometry16 import panels,S,PAD
import audit16
import rank16
import residuals
import bounds16
import relay
import check_relay
import mixed16
import hidden16
import compare
import retrospective
import validate


def verify_bundle():
    path=ROOT/"SHA256SUMS.txt"
    if not path.exists():
        return
    targets=set()
    for line in path.read_text(encoding="utf8").splitlines():
        value,name=line.split("  ",1)
        f=(ROOT/name).resolve()
        require(ROOT in f.parents and f.relative_to(ROOT).as_posix()==name and name not in targets,name)
        require(len(value)==64 and digest(f)==value,"changed bundle file",name)
        targets.add(name)
    require(path.name not in targets and "run.py" in targets and "results/summary.json" in targets)
    print("Verified",len(targets),"bundle file checksums.",flush=True)


def build(src,out):
    out.mkdir(exist_ok=False,parents=True)
    print("Checking the audit, polynomial filters, rank and relay construction.",flush=True)
    tests=dict(audit=audit16.run(out),rank=rank16.run(out),residuals=residuals.run(out),
               constants=bounds16.certificates(out),relay=relay.run(out),
               independent_relay=check_relay.run(out))
    print("Reconstructing the archived and fresh price boxes.",flush=True)
    archive,hardware,fresh=panels(src)
    tests["mixed"]=mixed16.run(fresh,out)
    tests["hidden"]=hidden16.run(fresh,out)
    stages=bounds16.comparison_stages()
    floors,_=compare.intervals(archive,fresh,stages,out)
    applicability=validate.verify_geometry(archive,fresh,out)
    archive_table=compare.replay_archive(src,archive,hardware,floors,out)
    print("Replaying lists and selection outcomes from the five selection blocks.",flush=True)
    fresh_table=compare.replay_fresh(src,fresh,floors,out)
    decisions=validate.summary_checks(src,out)
    margins=retrospective.price_sensitivity(fresh,stages,out)
    print("Computing the separate retrospective ceiling from the 15 evaluation blocks.",flush=True)
    held=retrospective.timing(src,fresh,out)
    validate.sanity(out,held)
    summary=dict(study="V16",source=dict(git_commit=CHECKOUT,git_manifest_blob=SHA_MANIFEST,
        zip_sha256=BASE,files=len(src.hashes)+1,packed_items=len(src.packed),
        atg_revision="d8a83e95f2784780115951f4e26343f0de305676",
        atg_source_blob="0a77d073455e0aad605714aed0fc009598b633a6"),
        status=dict(three_halves_universal="open",counterexample=False,
            direct_eight_consumer_loss_coefficient_upper=relay.dichotomy(8)["bound"],
            group354_first_certified=False,external_review=False,new_gpu_measurements=0,
            engineering="paused",hypothetical_stage="if_three_halves"),
        tests=tests,units_per_bit_length=S,rounding_pad_units=PAD,
        coverage=applicability,checks=decisions,archive=archive_table,fresh=fresh_table,
        sensitivity=margins,retrospective=held)
    dump(out/"summary.json",summary)
    for r in margins["margins"]:
        print("   ",r["stage"],r["margin"],flush=True)
    print("Verified 556 archive inputs and 288 fresh prefixes. Group 354 remains open.",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline",action="store_true",help="Also replay six unmodified V15 checks (requires NumPy)")
    parser.add_argument("--out",type=Path,help="Keep new data in this nonexistent directory instead of a comparison")
    parser.add_argument("--archive",type=Path,help="Read the exact V15 ZIP instead of the repository files")
    args=parser.parse_args()
    require(sys.version_info>=(3,10))
    verify_bundle()
    src=Source(args.archive)
    try:
        if args.baseline:
            src.baseline()
        if args.out:
            build(src,args.out)
            print("Wrote",args.out)
            return
        with TemporaryDirectory() as d:
            generated=Path(d)/"regenerated"
            build(src,generated)
            reference=ROOT/"results"
            files={p.name for p in generated.iterdir()}
            from checkout16 import results
            expected=list(results(reference))
            require(len(files)==len(expected)==36 and files=={k for k,_ in expected},"results inventory")
            for name,data in expected:
                require((generated/name).read_bytes()==data,"result mismatch",name)
            print("All",len(files),"V16 result files match byte for byte.",flush=True)
    finally:
        src.archive.close()


if __name__=="__main__":
    main()
