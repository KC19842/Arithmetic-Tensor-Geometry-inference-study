"""CPU replay and consistency checks for captured runs."""
import json
import re
from collections import defaultdict
from cases import (ROOT, BASE, MENU, TRIALS, SELECTION, REPS, definitions, np,
                   prepare, sha, read, save_csv)


def intervals(ratios, seed=772):
    rng=np.random.default_rng(seed)
    sample=rng.choice(ratios,(4000,len(ratios)),replace=True)
    lo,hi=np.quantile(np.median(sample,axis=1),[.025,.975])
    return tuple(round(float(x),6) for x in (np.median(ratios),lo,hi))


def load(phase,folder):
    jobs=definitions(phase)
    menu=BASE if phase=="packing" else MENU
    names=[r[0] for r in menu]
    info=json.loads((folder/"hardware.json").read_text(encoding="utf8"))
    assert info["phase"]==phase and info["unroll"]==REPS
    resources=defaultdict(dict)
    for row in read(folder/"resources.csv"):
        h=int(row["h"])
        resources[h][row["plan"]]=row
        occ=int(row["active_blocks"])*int(row["block"])/info["max_threads_per_multi_processor"]
        assert 0<occ<=1 and occ==float(row["occupancy"])
        assert int(row["dynamic_smem"])+int(row["static_smem"])<=info["shared_memory_per_block"]
        assert int(row["dynamic_smem"])==3*int(row["rows"])*(1<<h)//2
        log=(folder/f"compiler{h}.txt").read_text(encoding="utf8")
        assert row["symbol"] in log
    checks=read(folder/"checks.csv")
    assert len(checks)==len(jobs)*len(names)
    captures={(int(r["case"]),r["plan"]):r for r in checks}
    cases=read(folder/"events.csv")
    assert len(cases)==len(jobs)*TRIALS*len(names)
    rng=np.random.default_rng(info["seed"])
    order=[]
    for k in rng.permutation(len(jobs)):
        for i in range(-3,TRIALS):
            for j,n in enumerate(rng.permutation(names)):
                if i>=0:
                    order.append((k,i,j,n))
    times=defaultdict(lambda:defaultdict(list))
    for r,exp in zip(cases,order,strict=True):
        k=int(r["case"])
        assert (k,int(r["trial"]),int(r["pos"]),r["plan"])==exp
        times[k][r["plan"]].append((float(r["us"]),float(r["host_us"])))
    for k in times:
        for name in names:
            value=np.asarray(times[k][name])
            assert value.shape==(TRIALS,2) and np.isfinite(value).all() and value.min()>0
            times[k][name]=value
    return info,resources,captures,times


def checked(model,jobs,captures,k,names):
    data=prepare(model,*jobs[k])
    x,f,packed,y=data
    assert np.array_equal(packed & 15,f[:,:,::2]) and np.array_equal(packed>>4,f[:,:,1::2])
    hashes=sha(x),sha(f),sha(y)
    for name in names:
        r=captures[k,name]
        assert (r["input_hash"],r["table_hash"],r["output_hash"])==hashes
    return x


def common(k,job):
    h,n,kind,seed=job
    return dict(case=k,h=h,n=n,kind=kind,seed=seed)


def stats(k,job,rec):
    h,n,_,_=job
    result=[]
    for plan,a in rec.items():
        data=a[SELECTION:]
        med=float(np.median(data[:,0]))
        ratio,low,high=intervals(rec["packed"][SELECTION:,0]/data[:,0])
        result.append(dict(**common(k,job),plan=plan,trial5_us=float(np.median(a[:SELECTION,0])),
                      gpu_us=med,host_us=float(np.median(data[:,1])),Mquery_s=round(n/med,4),
                      packed_over_plan=ratio,lo=low,hi=high))
    return result
