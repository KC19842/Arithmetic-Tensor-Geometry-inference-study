"""Fixed, low-cost access-pattern rule for selecting exact four-bit table layouts."""
from tempfile import TemporaryDirectory
from time import perf_counter_ns as ns
from pathlib import Path
import argparse
from symmetry import (ROOT, np, prepare, score, collect, analyze, read, save_csv)

ORDER=6761
DEPTHS=(7,8,9)
PATTERNS=("pairs","uniform","repeat256","anchor","half","few","quarter","shift")


def tasks():
    return [(h,n,p,s) for h in DEPTHS for n in (65536,262144) for p in PATTERNS for s in (3121,8123)]


def choose(x):
    """For fixed symmetric tables only. Check 256 pairs of rows 37 positions apart."""
    if len(x)<293:
        return "packed"
    hits=np.count_nonzero((x[:256,0]==x[37:293,0])&(x[:256,1]==x[37:293,1]))
    return "packed" if hits>=16 else "triangular"


def build(model,job):
    h,n,kind,s=job
    if kind in PATTERNS[:4]:
        return prepare(model,*job)
    x,f,packed,_=prepare(model,h,n,"pairs",s)
    rng=np.random.default_rng(s+64)
    if kind in ("quarter","half"):
        use=rng.random(n)<(.25 if kind=="quarter" else .5)
        x[use,:2]=x[0,:2].copy()
    elif kind=="few":
        x[:,:2]=x[rng.integers(8,size=n),:2]
    elif kind=="shift":
        x[:1024,:2]=x[0,:2].copy()
    else:
        raise ValueError(kind)
    return x,f,packed,(score(x,f,h)%(1<<26)).astype(np.int32)


def assess(src,dst,measure=False):
    jobs=tasks()
    records=analyze(src,dst,jobs,build,ORDER,DEPTHS)
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    raw=[] if measure else read(src/"decision_time.csv")
    decisions=[]
    for i,job in enumerate(jobs):
        h,n,kind,seed=job
        x=build(model,job)[0]
        if measure:
            for trial in range(-3,15):
                start=ns()
                plan=choose(x)
                elapsed=(ns()-start)/1000
                if trial>=0:
                    raw.append(dict(case=i,trial=trial,plan=plan,us=elapsed))
        plan=choose(x)
        samples=[r for r in raw if int(r["case"])==i]
        assert [int(r["trial"]) for r in samples]==list(range(15)) and all(r["plan"]==plan for r in samples)
        setup=np.median([float(r["us"]) for r in samples])
        rows={r["plan"]:r for r in records if r["case"]==i}
        base,target=rows["packed"],rows[plan]
        oracle=min(rows[p]["gpu_us"] for p in ("triangular","blocked","packed"))
        decisions.append(dict(case=i,h=h,n=n,kind=kind,seed=seed,choice=plan,decision_us=setup,
                         chosen_bytes=target["bytes"],packed_over_plan=target["packed_over_plan"],
                         host_ratio=target["host_ratio"],vs_best=round(target["gpu_us"]/oracle,6),
                         **{f"ratio_{k}":round((k*base["gpu_us"]+base["conversion_us"])/
                             (k*target["gpu_us"]+setup+target["conversion_us"]),6) for k in (1,10,100,1000)}))
    if measure:
        save_csv(dst/"decision_time.csv",raw)
    save_csv(dst/"decision.csv",decisions)
    print("Exact layout choices",len(decisions))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        src=a.folder or ROOT/"packing/adaptive"
        with TemporaryDirectory() as tmp:
            assess(src,Path(tmp))
            for f in Path(tmp).glob("*.csv"):
                assert (src/f.name).read_bytes()==f.read_bytes(),f.name
    else:
        dst=a.folder or ROOT/"rerun/packing/adaptive"
        collect(dst,tasks(),build,ORDER,DEPTHS)
        assess(dst,dst,True)
