"""Verify the recorded CPU experiment, or measure into a fresh directory."""
from pathlib import Path
import argparse
import hashlib
import json
import tempfile
import bench
import cost
import width
import protocol
import stationary
import numpy as np


HERE=Path(__file__).resolve().parent


def exercise():
    # Test each label assignment under several tables, including
    # zero, maximum and unsorted receiver functions.
    rows=[]
    a,b=np.indices((16,16),dtype=np.uint8).reshape(2,-1)
    mat=protocol.direct_tables("dense")
    assert np.array_equal(width.finish(mat),np.eye(16,dtype=np.uint8))
    for place in protocol.PLACES:
        for mode in protocol.METHODS:
            for k,(f,g) in enumerate(((protocol.F,protocol.G),
                   (np.zeros(16,np.uint8),np.full(16,15,np.uint8)),
                   (np.full(16,15,np.uint8),np.full(16,15,np.uint8)),
                   (np.arange(16,dtype=np.uint8),np.arange(15,-1,-1,dtype=np.uint8)))):
                x,y,z=protocol.build(mode,place,"uniform",f,g)(a,b)
                # Independent scalar steps on Python integers
                ref=np.array([int(f[i])*int(g[j]) for i,j in zip(a,b)],np.uint8)
                assert np.array_equal(a,x) and np.array_equal(b,y) and np.array_equal(z,ref)
                assert x.dtype==y.dtype==z.dtype==np.uint8
                rows.append(dict(place=place,method=mode,table=k,labels=len(z),
                                 products_sha256=hashlib.sha256(z.tobytes()).hexdigest()))
    # Validate byte lengths on both entropy coding links in the skew panel.
    for n in bench.SIZES:
        x,y=bench.inputs("skew",n,bench.INPUT_SEED)
        for arr in (x,y,protocol.F[x],protocol.G[y],np.concatenate((x,y))):
            pack=protocol.prefix(arr)
            assert 8*len(pack)*16==47*len(arr)
            assert np.array_equal(arr,protocol.unprefix(pack,len(arr)))
    return rows


def export(dest,timings):
    stationary.verify(timings,dest)
    tests=exercise()
    bench.write(dest/"toy.csv",tests)
    bench.write(dest/"widths.csv",width.exhaustive())
    bench.write(dest/"ranges.csv",width.channels())
    bench.write(dest/"registers.csv",width.registers())
    bench.write(dest/"radices.csv",width.radix_checks())
    bench.write(dest/"two_labels.csv",width.negatives())
    checks=bench.fixtures()
    bench.write(dest/"fixtures.csv",checks)
    raw,peaks=bench.validate(timings)
    stats=cost.stats(raw,peaks)
    frontier=cost.pareto(stats)
    bench.write(dest/"costs.csv",stats)
    bench.write(dest/"pareto.csv",frontier)
    good=[r for r in frontier if r["efficient"]]
    families=sorted({r["method"] for r in good})
    subset=[r for r in frontier if r["method"] in ("dense","factor","stream")]
    clear=sum("packed" in r["separated_intervals"].split() for r in subset)
    stream=[r["relative"] for r in stats if r["method"]=="stream"]
    facts=dict(basis=width.basis(),toy_records=sum(r["labels"] for r in tests),
               reciprocal_rows=len(subset),separated_packed_dominance=clear,
               paired_stream_ratio_range=[min(map(float,stream)),max(map(float,stream))],
               replay_checks=len(checks),measurements=len(raw),frontier_rows=len(frontier),
               efficient_methods=families)
    (dest/"summary.json").write_text(json.dumps(facts,indent=2)+"\n",encoding="utf8",newline="\n")
    return facts


def main():
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--measure",type=Path,help="Write a fresh run, including timings, to this new directory")
    args=ap.parse_args()
    if args.measure:
        args.measure.mkdir(parents=True,exist_ok=False)
        bench.measure(args.measure)
        stationary.measure(args.measure)
        facts=export(args.measure,args.measure)
    else:
        old=HERE/"results"
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            facts=export(path,old)
            frozen={"timings.csv","host.csv","trace.csv","stationary_times.csv"}
            assert {p.name for p in path.iterdir()}|frozen=={p.name for p in old.iterdir()}
            for f in path.iterdir():
                assert f.read_bytes()==(old/f.name).read_bytes(),f.name
    print("Two-label CPU checks passed",facts,flush=True)


if __name__=="__main__":
    main()
