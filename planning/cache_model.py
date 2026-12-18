"""Table-only cache sensitivity. Nothing in this file reads a GPU counter."""
from collections import OrderedDict
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"phase2"))
from cases import ROOT, MENU, read, definitions, prepare, save_csv, np


def stream(x,h,plan):
    """CTA-major, logical warp-instruction order. A sector contains 32 bytes."""
    _,block,steps,rows=next(v for v in MENU if v[0]==plan)
    n=len(x)
    d=1<<h
    ids=np.arange(n).reshape(-1,steps,block)
    if plan.endswith("near"):
        ids=np.arange(n).reshape(-1,block,steps).transpose(0,2,1)
    q=x[ids]
    valid=np.ones(q.shape[:-1],bool)
    if plan.startswith("memo"):
        valid[:,1]=(q[:,0]!=q[:,1]).any(-1)
    field=np.arange(3)
    i=(q[:,:,:,[0,1,0,1],None]>>(h*field))&(d-1)
    j=(q[:,:,:,[2,3,3,2],None]>>(h*field))&(d-1)
    div=32 if plan=="byte" else 64
    sector=((field*d+i)*d+j)//div
    ask=np.where(valid[:,:,:,None,None]&(i>=rows),sector,-1)
    groups=np.sort(ask.transpose(0,1,3,4,2).reshape(len(ids),-1,32),axis=-1)
    fresh=groups>=0
    fresh[:,:,1:] &= groups[:,:,1:]!=groups[:,:,:-1]
    fill=[f*d*d//div+k for f in range(3) for k in range(rows*d//div)]
    return [fill+g[mask].tolist() for g,mask in zip(groups,fresh)]


def simulate(requests,sm,capacity,l2):
    """Fully associative LRU per logical SM and for a single lower tier."""
    lower=OrderedDict()
    banks=[OrderedDict() for _ in range(sm)]
    stats=[]
    for iteration in range(2):
        total=miss=load=0
        for cta,addresses in enumerate(requests):
            upper=banks[cta%sm]
            total+=len(addresses)
            for s in addresses:
                if s in upper:
                    upper.move_to_end(s)
                    continue
                miss+=1
                upper[s]=True
                if len(upper)>capacity:
                    upper.popitem(last=False)
                if s in lower:
                    lower.move_to_end(s)
                    continue
                load+=1
                lower[s]=True
                if len(lower)>l2:
                    lower.popitem(last=False)
        stats.append((total,miss,load))
    return stats


def analyze(src,out):
    assert simulate([[1,2,1],[1,2]],2,2,3)==[(5,4,2),(5,0,0)]
    assert simulate([[0,1,2,0]],1,1,1)==[(4,4,4),(4,3,3)]
    info=json.loads((src/"hardware.json").read_text(encoding="utf8"))
    resources={(int(r["h"]),r["plan"]):r for r in read(src/"resources.csv")}
    traces={(int(r["case"]),r["plan"]):r for r in read(src/"features.csv")}
    times={(int(r["case"]),r["plan"]):r for r in read(src/"times.csv")}
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    rows=[]
    for k,job in enumerate(definitions("confirm_small")):
        h,n,kind,seed=job
        if seed!=1531 or kind not in ("pairs","uniform","prefix8","stride"):
            continue
        x=prepare(model,*job)[0]
        for plan,block,per,hot in MENU:
            addresses=stream(x,h,plan)
            if plan!="byte":
                row=traces[k,plan]
                observed=sum(map(len,addresses[:int(row["sample"])//(block*per)]))
                assert observed==int(row["lookup_sectors"])+int(row["fill_sectors"])
            r=resources[h,plan]
            dynamic=int(r["dynamic_smem"])
            active=min(int(r["active_blocks"]),-(-len(addresses)//info["multi_processor_count"]))
            pool=info["shared_memory_per_multiprocessor"]-active*dynamic
            for scenario,l1,l2 in [("isolated",96*1024,info["L2_cache_size"]),
                                   ("pressure",32*1024,128*1024)]:
                upper=max(0,min(pool,l1))
                pair=simulate(addresses,info["multi_processor_count"],upper//32,l2//32)
                for iteration,(total,miss,load) in enumerate(pair):
                    rows.append(dict(case=k,h=h,kind=kind,plan=plan,scenario=scenario,
                        pass_no=iteration+1,sm_count=info["multi_processor_count"],
                        assumed_L1_bytes=upper,assumed_L2_bytes=l2,
                        requested_sector_bytes=32*total,sim_L2_read_bytes=32*miss,
                        sim_lower_bytes=32*load,sim_L1_hit=round(1-miss/total,6) if total else "",
                        sim_L2_hit=round(1-load/miss,6) if miss else "",
                        measured_gpu_us=times[k,plan]["gpu_us"]))
    out.mkdir(exist_ok=True,parents=True)
    save_csv(out/"cache_model.csv",rows)
    print(len(rows),"modeled table traces including cold and second passes")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--src",type=Path,default=ROOT/"planning/results/confirm_small")
    p.add_argument("--out",type=Path,default=ROOT/"rerun/confirm_small")
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        with TemporaryDirectory() as tmp:
            analyze(a.src,Path(tmp))
            assert (Path(tmp)/"cache_model.csv").read_bytes()==(a.src/"cache_model.csv").read_bytes()
    else:
        analyze(a.src,a.out)
