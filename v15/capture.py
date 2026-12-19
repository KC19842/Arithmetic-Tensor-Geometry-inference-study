"""Collect V15 with the original V6 CUDA/NVRTC loader and kernels. No source variants."""
import argparse
from datetime import datetime,timezone
import gzip
import json
import platform
from statistics import median
from time import perf_counter_ns as ns
from pathlib import Path
import sys
import numpy as np
from support import HERE,BASE,NAMES,ALL,MODEL,require,digest,record,read,hash_obj,check_base
import design as d
import instruments
import cases
import policy

LOCKED=["PROTOCOL.md","capture.py","design.py","instruments.py","support.py","analysis15.py"]
FROZEN=["scores/score.cu","scores/task.py","scores/results/model.npz","planning/variants.cu",
        "planning/policy.py","planning/prices.py","planning/screening.py","phase2/device.py","phase2/cases.py"]
PHASES=["fit","validation","confirm","wall"]
LOCK=HERE/"lock.json"


def utc():
    return datetime.now(timezone.utc).isoformat()


def freeze():
    return dict(version=15,base="b45e7fded903d9467c7918dff6a3378267e46869",seeds=d.FOLD,
                sources={name:digest(HERE/name) for name in LOCKED},
                inputs={name:digest(BASE/name) for name in FROZEN},sizes=list(d.SIZES),
                replays=d.REPS,batches=d.WALL,wall_blocks=d.ROLLS,threshold=d.THRESHOLD,
                inference_unit="input seed",bootstraps=d.BOOTS,bootstrap_seed=d.BOOTSEED)


def verify_lock():
    require(read(LOCK)["specification"]==freeze(),"locked source or protocol changed")
    return digest(LOCK)


def read_group(path):
    with gzip.open(path,"rt",encoding="utf8") as f:
        return json.load(f)


def write_group(path,items):
    tmp=path.with_suffix(".part")
    payload=json.dumps(items,allow_nan=False,separators=(",",":")).encode()
    require(not path.exists() and not tmp.exists(),path)
    tmp.write_bytes(gzip.compress(payload,compresslevel=4,mtime=0))
    require(read_group(tmp)==items,"group serialization",path)
    tmp.rename(path)


def specs(phase):
    for spec in d.groups("confirm" if phase=="wall" else phase):
        group,seed,h,kind=spec
        if phase!="wall" or (h==8 and kind!="uniform"):
            yield spec


def path_for(root,phase,group):
    return root/phase/f"group_{group:03d}.json.gz"


def raw(root,phase):
    for group,*_ in specs(phase):
        yield from read_group(path_for(root,phase,group))


def median_map(r,stage):
    # Only the block label specified by the caller is visible here.
    store={p:[] for p in ALL}
    for label,trial,order,times in r["blocks"]:
        if label==stage:
            for name,t in zip(order,times,strict=True):
                store[name].append(t)
    return {p:median(v) for p,v in store.items()}


def learn(root,phase):
    if phase=="fit":
        return {}
    fit=dict(cost=d.training_cost((r["case"],median_map(r,"select")) for r in raw(root,"fit")))
    if phase=="validation":
        return fit
    val,best=d.validation_score((r["decisions"],median_map(r,"calibrate")) for r in raw(root,"validation"))
    fit.update(validation=val,best=best)
    return fit


def verify_result(output,y,where):
    require(np.array_equal(output,y),"wrong CUDA integers",where)


def capture_graph(mod,name,xg,table,yg,count):
    graph=torch.cuda.CUDAGraph()
    graph.capture_begin()
    for _ in range(count):
        mod.launch(name,xg,table,yg)
    graph.capture_end()
    return graph


def elapsed(first,last):
    last.synchronize()
    return round(first.elapsed_time(last)*1000,7)


def pair():
    return torch.cuda.Event(enable_timing=True),torch.cuda.Event(enable_timing=True)


def device_cell(mod,info,stage,model,case,data,stream,mon,expected):
    cid,h=case["cid"],case["h"]
    x,f,pack,y=data
    t0=ns()
    feats,intrinsic,all_features=d.features(x,h,mod.meta,info)
    require(intrinsic==expected or expected is None,cid,"prefix features changed")
    case.update(period=int(d.periodic(x)),intrinsic_sha=intrinsic,trace_sha=all_features)
    t1=ns()
    xh=torch.from_numpy(x).pin_memory()
    xg=torch.empty_like(xh,device="cuda")
    fg=torch.from_numpy(f).cuda()
    pg=torch.from_numpy(pack).cuda()
    yg=torch.empty(len(x),dtype=torch.int32,device="cuda")
    out=torch.empty_like(yg,device="cpu",pin_memory=True)
    xg.copy_(xh,non_blocking=True)
    stream.synchronize()
    t2=ns()
    a,b=pair()
    graphs={}
    overhead={}
    checks={}
    probe={p:[] for p in ALL}
    item=dict(case=case,features=feats,trace_us=(t1-t0)/1000,
              setup_us=(t2-t1)/1000,graphs_us=overhead,outputs=checks,blocks=[])
    start_order=[ALL[i] for i in d.rng(4,cid).permutation(len(ALL))]
    try:
        for p in start_order:
            table=fg if p=="byte" else pg
            s=ns()
            yg.fill_(-1)
            mod.launch(p,xg,table,yg)
            stream.synchronize()
            before=ns()
            out.copy_(yg)
            verify_result(out.numpy(),y,(cid,p,"single"))
            s2=ns()
            g=capture_graph(mod,p,xg,table,yg,d.REPS)
            graphs[p]=g
            yg.fill_(-1)
            g.replay()
            stream.synchronize()
            overhead[p]=[(before-s)/1000,(ns()-s2)/1000]
            out.copy_(yg)
            verify_result(out.numpy(),y,(cid,p,"replay"))
            checks[p]=cases.sha(out.numpy())
        item["before"]=mon.observe()
        decided=False
        count=0
        for label,trial,order in d.permutations(cid,stage):
            if label in ("calibrate","eval") and not decided:
                s=ns()
                require(all(len(v)==5 for v in probe.values()))
                item["decisions"]=d.choose(x,h,feats,model,{p:median(v) for p,v in probe.items()})
                item["all_orders_us"]=(ns()-s)/1000
                item["decision_after_blocks"]=len(item["blocks"])
                decided=True
            times=[]
            for p in order:
                a.record(stream)
                graphs[p].replay()
                b.record(stream)
                us=round(elapsed(a,b)/d.REPS,7)
                require(us>0,cid,label,trial,p)
                # Only the last write of each 32-launch graph is externally visible.
                # Validate every row after the timed event, including the warm-ups.
                out.copy_(yg,non_blocking=True)
                stream.synchronize()
                verify_result(out.numpy(),y,(cid,label,trial,p))
                count+=1
                times.append(us)
                if label=="select":
                    probe[p].append(us)
            item["blocks"].append([label,trial,order,times])
        item["after"]=mon.observe()
        item["checked_blocks"]=count
        transfer=[]
        for j in range(6):
            a.record(stream)
            xg.copy_(xh,non_blocking=True)
            b.record(stream)
            tx=elapsed(a,b)
            a.record(stream)
            out.copy_(yg,non_blocking=True)
            b.record(stream)
            rx=elapsed(a,b)
            verify_result(out.numpy(),y,(cid,"transfers",j))
            if j:
                transfer.append([tx,rx])
        item.update(transfer_us=transfer)
    finally:
        for g in graphs.values():
            g.reset()
    return item


def wall_arm(mod,info,model,cid,rep,slot,method,budget,data,stream):
    # Device and JIT are common and already warm. Start before allocations
    # and selection. The prepared CPU table is copied at every policy startup.
    x,f,pack,y=data
    start=ns()
    xh=torch.from_numpy(x).pin_memory()
    out=torch.empty((d.WALL,len(x)),dtype=torch.int32,pin_memory=True)
    xg=xh.cuda()
    pg=torch.from_numpy(pack).cuda()
    yg=torch.empty(len(x),dtype=torch.int32,device="cuda")
    stream.synchronize()
    alloc=ns()
    feats=None
    if method in ("hardware","combined","price","plus"):
        feats=policy.trace(x,mod.h,mod.meta,info)
    shortlist=d.take(method,budget,x,mod.h,feats,model)
    ranked=ns()
    graphs={}
    blocks=[]
    try:
        if budget:
            first,last=pair()
            for p in shortlist:
                graphs[p]=capture_graph(mod,p,xg,pg,yg,d.REPS)
            probe={p:[] for p in shortlist}
            for j,order in enumerate(d.wall_schedule(cid,rep,slot,shortlist)):
                times=[]
                for p in order:
                    first.record(stream)
                    graphs[p].replay()
                    last.record(stream)
                    us=round(elapsed(first,last)/d.REPS,7)
                    require(us>0,cid,p)
                    times.append(us)
                    if j>=3:
                        probe[p].append(us)
                blocks.append([order,times])
            winner=d.pick(shortlist,{p:median(v) for p,v in probe.items()})
        else:
            winner=shortlist[0]
        selected=ns()
        run=capture_graph(mod,winner,xg,pg,yg,1)
        views=list(out.unbind(0))
        setup=ns()
        for view in views:
            xg.copy_(xh,non_blocking=True)
            run.replay()
            view.copy_(yg,non_blocking=True)
            stream.synchronize()
        end=ns()
        run.reset()
        verify_result(out.numpy(),np.broadcast_to(y,out.shape),(cid,rep,slot,method))
    finally:
        for g in graphs.values():
            g.reset()
    return dict(rep=rep,slot=slot,method=method,probes=budget,shortlist=shortlist,chosen=winner,
                allocation_ns=alloc-start,ranking_ns=ranked-alloc,selection_ns=selected-ranked,
                graph_ns=setup-selected,service_ns=end-setup,total_ns=end-start,
                calibration=blocks,checked_outputs=d.WALL*len(y))


def wall_cell(mod,info,model,case,data,stream,mon):
    cid=case["cid"]
    results=[]
    before=mon.observe()
    for rep in range(d.ROLLS):
        for slot,(b,method) in enumerate(d.wall_order(cid,rep,model)):
            r=wall_arm(mod,info,model,cid,rep,slot,method,b,data,stream)
            results.append(r)
    return dict(case=case,before=before,after=mon.observe(),runs=results)


def run_phase(root,stage):
    global torch
    lock=verify_lock()
    check_base()
    where=root/stage
    where.mkdir(parents=True,exist_ok=False)
    model=learn(root,stage)
    record(where/"model.json",model)
    # Writing model.json before initialization makes the frozen policy visible.
    t=ns()
    import torch
    import device
    imported=ns()
    require(torch.cuda.is_available() and torch.cuda.device_count()==1,"Require one visible CUDA GPU")
    torch.cuda.set_device(0)
    torch.empty(1,device="cuda")
    stream=torch.cuda.Stream()
    torch.cuda.synchronize()
    initialized=ns()
    props=torch.cuda.get_device_properties(0)
    fields=("name","major","minor","total_memory","multi_processor_count","warp_size","max_threads_per_block",
            "max_threads_per_multi_processor","shared_memory_per_block","shared_memory_per_multiprocessor","L2_cache_size")
    info={field:getattr(props,field) for field in fields}
    info.update(cuda=torch.version.cuda,torch=str(torch.__version__),numpy=np.__version__)
    monitor=instruments.Monitor()
    meta=dict(start_utc=utc(),stage=stage,lock=lock,model=digest(where/"model.json"),info=info,
              import_us=(imported-t)/1000,initialize_us=(initialized-imported)/1000,system=instruments.config(),
              modules={},initial=monitor.observe())
    record(where/"start.json",meta)
    tasks=list(specs(stage))
    mods={}
    files={}
    try:
        with np.load(MODEL,allow_pickle=False) as bundle:
            tables=dict(bundle)
        for h in sorted({spec[2] for spec in tasks}):
            mods[h]=mod=device.Module(h,info,plan=True)
            require(list(mod.meta)==ALL and len({mod.meta[p]["symbol"] for p in d.SIMPLE})==1)
            meta["modules"][str(h)]=dict(compile_ms=mod.compile_ms,resources=mod.meta,log=mod.log)
        record(where/"startup.json",meta)
        with torch.cuda.stream(stream):
            for i,spec in enumerate(tasks):
                group,seed,h,kind=spec
                packet=[]
                fingerprint=None
                for case,data in d.corpus(tables,spec):
                    if stage=="wall":
                        if not d.primary(h,kind,case["arm"]):
                            continue
                        result=wall_cell(mods[h],info,model,case,data,stream,monitor)
                    else:
                        result=device_cell(mods[h],info,stage,model,case,data,stream,monitor,fingerprint)
                        fingerprint=result["case"]["intrinsic_sha"]
                    packet.append(result)
                path=path_for(root,stage,group)
                write_group(path,packet)
                files[path.name]=digest(path)
                if i%4==0 or i+1==len(tasks):
                    print(stage,"completed",i+1,"/",len(tasks),monitor.observe(),flush=True)
    finally:
        for mod in mods.values():
            mod.close()
        monitor.close()
    record(where/"complete.json",dict(end_utc=utc(),groups=files,system=instruments.config(),
        startup=digest(where/"startup.json"),start=digest(where/"start.json"),model=digest(where/"model.json")))


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("phase",choices=PHASES+["all","lock"])
    a.add_argument("destination",type=Path)
    opts=a.parse_args()
    if opts.phase=="lock":
        check_base()
        require(not opts.destination.exists(),"Do not overwrite an existing protocol")
        record(opts.destination,dict(timestamp=utc(),specification=freeze()))
        print(digest(opts.destination))
    elif opts.phase=="all":
        require(not opts.destination.exists(),"A fresh directory is required")
        for phase in PHASES:
            run_phase(opts.destination,phase)
    else:
        run_phase(opts.destination,opts.phase)
