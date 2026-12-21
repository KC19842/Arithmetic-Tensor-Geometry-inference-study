"""Offline V17 reconstruction. Python 3.10 or later, with the standard library."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from certify import PRIOR,ROOT,ATG,V16,check,dump,crosscheck as check_logs

PIN="452fb76e3f910111a41c23d89a4ba5f0886927fd1b92a4f64405d2b67ab93890"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(base,pin=None):
    m=base/"SHA256SUMS.txt"
    if pin:
        check(digest(m)==pin,"V16 inventory mismatch")
    paths=set()
    for line in m.read_text(encoding="utf8").splitlines():
        val,k=line.split("  ",1)
        p=(base/k).resolve()
        check(base in p.parents and p.relative_to(base).as_posix()==k and k not in paths,k)
        check(digest(p)==val,"checksum",k)
        paths.add(k)
    check("run.py" in paths and "results/summary.json" in paths)
    return paths


def build(out):
    out.mkdir(parents=True,exist_ok=False)
    check(len(verify(PRIOR,PIN))==58)
    sys.path.insert(1,str(PRIOR))
    import split
    import sectors
    import replay
    import independent
    import finite_tests
    import adversary
    import obstruction
    import fibres
    import refine
    import parity
    import crosscheck
    import markers
    import marker_check
    import barrier
    import contexts
    from geometry16 import panels
    from evidence import Source
    source=Source()
    try:
        archive,hardware,fresh=panels(source)
        print("Verified the V16 checksums and reconstructed the pinned V15 inputs.",flush=True)
        full=split.collect((archive,fresh),out)
        profiles=markers.collect(out)
        hidden=sectors.run(fresh["354"][2],out)
        print("XOR sector family, all lifts",hidden["five_part_type"],flush=True)
        proof=fibres.finite(fresh["354"][2],out)
        proof["small_two_letter_cover"]=fibres.toy_cover()
        proof["adversarial_tests"]=adversary.run(out)
        limit=obstruction.run(fresh["354"][2],out)
        two_error=refine.run(out)
        remote=parity.run(out)
        print("Remote subset projection, all lifts",remote["subset"]["loss_up"],flush=True)
        print("Finite brief",proof["brief_finite"],"uniform contexts",proof["uniform_48"],flush=True)
        print("Counterexample to the method checked on",limit["masks"],"subsets.",flush=True)
        decision=replay.decisions(source,archive,hardware,fresh,out)
        print("Unrestricted group 354 coefficient",decision["group354_upper"],flush=True)
        print("Tighter prices",decision["coverage"]["tighter"],flush=True)
        audit=independent.run(out,(archive,fresh))
        audit["markers"]=marker_check.profiles(out)
        obstacle=barrier.run(fresh["354"][2],out)
        conditional=contexts.run(fresh["354"][2],out,decision["sensitivity"])
        audit["two_error_checks"]=crosscheck.run(out,remote)
        audit["integer_log_tests"]=check_logs()
        audit["local_contractions"]=finite_tests.run(out)
        dump(out/"summary.json",dict(version=17,parent=V16,manuscript=ATG,
             status=dict(universal_three_halves="open",unrestricted_group_354="open",
                         hardware_measurements=0,external_review=False,admissible_counterexample=False),
             split_profiles=full,marker_profiles=profiles,sector_example=hidden,finite_proof=proof,method_limitation=limit,
             two_error=two_error,remote_parity=remote,replay=decision,independent=audit,
             marker_barrier=obstacle,conditional_variance=conditional))
        print("Verified the extra reader on",audit["extra_site_reproofs"],"prior relay rows.",flush=True)
    finally:
        source.archive.close()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,help="Write results into a new directory instead of comparing.")
    args=parser.parse_args()
    check(sys.version_info>=(3,10))
    if not args.out or (ROOT/"SHA256SUMS.txt").exists():
        verified=verify(ROOT)
        check(sum(s.startswith("results/") for s in verified)==31,"expected 31 result files")
    if args.out:
        build(args.out)
        return
    with TemporaryDirectory() as d:
        tmp=Path(d)/"generated"
        build(tmp)
        ref=ROOT/"results"
        names={p.name for p in tmp.iterdir()}
        check(names=={p.name for p in ref.iterdir()},"inventory mismatch")
        for name in sorted(names):
            check((tmp/name).read_bytes()==(ref/name).read_bytes(),"output changed",name)
        print("Verified all",len(names),"V17 result files byte for byte.")


if __name__=="__main__":
    main()
