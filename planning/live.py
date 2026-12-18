"""Choose a packed CUDA schedule before compiling. Compare actual tuning against independent evaluation.

Python callers can use shortlist(x,h,policy,...) on codes without a GPU, or
call tune() on already-resident tensors from a non-default CUDA stream.
"""
import json
import argparse
import re
from pathlib import Path
from time import perf_counter_ns as ns
import numpy as np
from policy import NAMES, trace, proposals
from screening import retain, guard
from cases import ROOT, prepare, sha, save_csv, read, REPS, SELECTION
from confirm import pilot_order

POLICIES=("byte","packed","hardware","geometry","combined","replacement","guard",
          "prior","random","cut5","prior5","tune10")
SEEDS=(4213,4703,5479)
ORDER=7281


def jobs():
    return [(h,65536,kind,seed) for h in (7,8,9)
            for kind in ("pairs","stride","prefix8","shift") for seed in SEEDS]


def profile(src):
    folder=src/"expanded"
    info=json.loads((folder/"hardware.json").read_text(encoding="utf8"))
    res={h:{} for h in (7,8,9)}
    for row in read(folder/"resources.csv"):
        res[int(row["h"])][row["plan"]]=row
    return info,res,pilot_order(src)


def shortlist(x,h,policy,seed=0,profile_data=None):
    """Only the opt-in model-based methods need cached occupancy metadata."""
    if policy in ("byte","packed"):
        return [policy]
    if policy=="guard":
        return guard(x)[:3]
    if policy=="cut5":
        return retain(x,h)
    if policy=="random":
        order=np.random.default_rng(seed+3731).random(len(NAMES))
        return [NAMES[i] for i in np.argsort(order,kind="stable")[:3]]
    if policy=="tune10":
        return NAMES[:]
    if profile_data is None:
        raise ValueError("Call profile() for this policy")
    info,res,prior=profile_data
    if policy in ("prior","prior5"):
        return sorted(NAMES,key=prior.get)[:5 if policy=="prior5" else 3]
    features=trace(x,h,res[h],info)
    return proposals(features,seed,prior)[policy][:3]


def names_in(log):
    return sorted(set(re.findall(r"Compiling entry function '([^']+)'",log)))


def tune(mod,choices,xg,fg,pg,yg,rng,stream):
    """Three warmups, five measured blocks, then one actual application of the winner."""
    import torch
    graphs={}
    values={p:[] for p in choices}
    try:
        if len(choices)>1:
            a,b=(torch.cuda.Event(enable_timing=True) for _ in range(2))
            for name in choices:
                g=torch.cuda.CUDAGraph()
                g.capture_begin()
                for _ in range(REPS):
                    mod.launch(name,xg,pg,yg)
                g.capture_end()
                graphs[name]=g
            for i in range(-3,SELECTION):
                for p in rng.permutation(choices):
                    a.record(stream)
                    graphs[p].replay()
                    b.record(stream)
                    b.synchronize()
                    if i>=0:
                        values[p].append(round(a.elapsed_time(b)*1000/REPS,7))
            winner=min(choices,key=lambda key:float(np.median(values[key])))
        else:
            winner=choices[0]
        mod.launch(winner,xg,fg if winner=="byte" else pg,yg)
        stream.synchronize()
    finally:
        for g in graphs.values():
            g.reset()
    return winner,values


def experiment(src,out):
    import torch
    from device import hardware, Module, symbol_for
    from run import measure
    torch.cuda.set_device(0)
    torch.empty(1,device="cuda")
    info=hardware()
    meta=profile(src)
    for key in ("name","major","minor","multi_processor_count","shared_memory_per_block"):
        if info[key]!=meta[0][key]:
            raise ValueError("Rebuild the expanded resource profile for this GPU")
    out.mkdir(exist_ok=True,parents=True)
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    stream=torch.cuda.Stream()
    rng=np.random.default_rng(ORDER)
    rows,logs,eval_rows,eval_checks,calibration=[],{},[],[],[]
    tasks=jobs()
    # Warm CUDA/NVRTC on a separate call. The timer below still recompiles each arm.
    Module(7,info,enabled=["packed"]).close()
    with torch.cuda.stream(stream):
        for pos,case in enumerate(rng.permutation(len(tasks))):
            h,n,kind,seed=tasks[case]
            data=prepare(model,*tasks[case])
            x,f,pack,expected=data
            xg,fg,pg=(torch.from_numpy(v).cuda() for v in (x,f,pack))
            yg=torch.empty(n,device="cuda",dtype=torch.int32)
            stream.synchronize()
            for slot,method in enumerate(rng.permutation(POLICIES)):
                tune_seed=5000+int(case)*100+int(slot)
                rg=np.random.default_rng(tune_seed)
                yg.fill_(-1)
                stream.synchronize()
                t0=ns()
                choices=shortlist(x,h,method,seed,meta)
                t1=ns()
                m=Module(h,info,enabled=choices)
                try:
                    t2=ns()
                    best,measurements=tune(m,choices,xg,fg,pg,yg,rg,stream)
                    t3=ns()
                    actual=yg.cpu().numpy()
                    np.testing.assert_array_equal(actual,expected)
                    assert names_in(m.log)==sorted({symbol_for(p,h) for p in choices})
                    for p,values in measurements.items():
                        if values:
                            calibration.append(dict(case=int(case),method=method,plan=p,
                                              **{f"us{i}":v for i,v in enumerate(values)}))
                    key="sm"+str(h)+"_"+"_".join(names_in(m.log))
                    if key not in logs:
                        logs[key]=m.log
                    rows.append(dict(case=int(case),slot=slot,method=method,choices=" ".join(choices),
                                     selected=best,log_key=key,entries=len(names_in(m.log)),
                                     ranking_us=(t1-t0)/1000,jit_load_us=(t2-t1)/1000,
                                     tune_execute_us=(t3-t2)/1000,total_us=(t3-t0)/1000,
                                     output_sha=sha(actual)))
                finally:
                    m.close()
            # A separately compiled common module supplies disjoint validation and oracle timing.
            common=Module(h,info)
            try:
                a,b=measure(common,data,np.random.default_rng(2000+int(case)),stream,int(case))
                eval_rows.extend(a)
                eval_checks.extend(b)
            finally:
                common.close()
            if (pos+1)%3==0:
                print("Live precompilation",pos+1,"of",len(tasks),flush=True)
    for fname,data in [("startup",rows),("calibration",calibration),
                       ("evaluation",eval_rows),("checks",eval_checks)]:
        save_csv(out/(fname+".csv"),data)
    for name,data in [("hardware",info),("compiler",logs)]:
        (out/(name+".json")).write_text(json.dumps(data,indent=2)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--src",type=Path,default=ROOT/"planning/results")
    p.add_argument("--out",type=Path,default=ROOT/"rerun/live")
    a=p.parse_args()
    experiment(a.src,a.out)
