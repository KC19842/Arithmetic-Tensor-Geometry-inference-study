"""Collect paired CUDA observations, plus host-to-host latencies. No ranking uses test trials."""
import argparse
import json
from time import perf_counter_ns as ns
import torch
from cases import (ROOT, np, definitions, prepare, sha, REPS, TRIALS, save_csv)
from device import Module, hardware


def measure(mod, data, rng, stream, key, layouts=None):
    x,f,packed,expected=data
    host=torch.from_numpy(x).pin_memory()
    xg=host.cuda()
    fg=torch.from_numpy(f).cuda()
    pg=torch.from_numpy(packed).cuda()
    extra={k:torch.from_numpy(t).cuda() for k,t in (layouts or {}).items()}
    yg=torch.empty(len(x),dtype=torch.int32,device="cuda")
    output=torch.empty(len(x),dtype=torch.int32,pin_memory=True)
    graphs={}
    checks=[]
    times=[]
    start,end=(torch.cuda.Event(enable_timing=True) for _ in range(2))
    for name,m in mod.meta.items():
        table=extra.get(name,fg if name=="byte" else pg)
        mod.launch(name,xg,table,yg)
        stream.synchronize()
        durations=[]
        for count in (1,REPS):
            before=ns()
            graph=torch.cuda.CUDAGraph()
            graph.capture_begin()
            for _ in range(count):
                mod.launch(name,xg,table,yg)
            graph.capture_end()
            yg.fill_(-1)
            graph.replay()
            stream.synchronize()
            durations.append(round((ns()-before)/1000,3))
            actual=yg.cpu().numpy()
            if not np.array_equal(expected,actual):
                raise RuntimeError((key,name,count,np.count_nonzero(expected!=actual)))
            graphs[name,count]=graph
        checks.append(dict(case=key,plan=name,input_hash=sha(x),table_hash=sha(f),
                           output_hash=sha(actual),capture_1_us=durations[0],capture_16_us=durations[1]))
    for trial in range(-3,TRIALS):
        for pos,name in enumerate(rng.permutation(list(mod.meta))):
            start.record(stream)
            graphs[name,REPS].replay()
            end.record(stream)
            end.synchronize()
            gpu=start.elapsed_time(end)*1000/REPS
            t=ns()
            xg.copy_(host,non_blocking=True)
            graphs[name,1].replay()
            output.copy_(yg,non_blocking=True)
            stream.synchronize()
            wall=(ns()-t)/1000
            if trial>=0:
                times.append(dict(case=key,trial=trial,pos=pos,plan=name,
                                  us=round(gpu,7),host_us=round(wall,3)))
            if trial==0 and not np.array_equal(output.numpy(),expected):
                raise RuntimeError("Transfer mismatch")
    for g in graphs.values():
        g.reset()
    return times,checks


def run(phase,out):
    out.mkdir(exist_ok=True,parents=True)
    torch.cuda.set_device(0)
    torch.empty(1,device="cuda")
    info=hardware()
    seed={"pilot":570,"expanded":571,"packing":572,"confirm_small":3775,"confirm_large":3776}[phase]
    rng=np.random.default_rng(seed)
    jobs=definitions(phase)
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    modules={}
    stamps={}
    rows,checks,resources=[],[],[]
    for h in sorted({a[0] for a in jobs}):
        mod=Module(h,info,phase!="packing")
        modules[h]=mod
        stamps[h]=mod.compile_ms
        resources.extend(mod.meta.values())
        (out/f"compiler{h}.txt").write_text(mod.log,encoding="utf8",newline="\n")
    info.update(phase=phase,seed=seed,unroll=REPS,compile_load_ms=stamps)
    (out/"hardware.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8",newline="\n")
    save_csv(out/"resources.csv",resources)
    stream=torch.cuda.Stream()
    try:
        with torch.cuda.stream(stream):
            for i,k in enumerate(rng.permutation(len(jobs))):
                h,n,kind,s=jobs[k]
                times,verified=measure(modules[h],prepare(model,h,n,kind,s),rng,stream,int(k))
                rows.extend(times)
                checks.extend(verified)
                if (i+1)%8==0:
                    print(phase,i+1,"of",len(jobs),flush=True)
    finally:
        for mod in modules.values():
            mod.close()
    save_csv(out/"events.csv",rows)
    save_csv(out/"checks.csv",checks)
    print(len(rows),"timed observations,",len(checks),"verified case/plan pairs")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["pilot","expanded","packing","confirm_small","confirm_large"])
    p.add_argument("--out",type=type(ROOT),default=ROOT/"rerun")
    a=p.parse_args()
    run(a.phase,a.out/a.phase)
