"""Full MNIST score pipeline and fixed-catalog replay. NumPy is enough for --verify."""
import argparse
import json
import tempfile
from time import perf_counter_ns as ns
from cases import (ROOT, Path, np, read, save_csv, sha, score)
from evidence import intervals
from task import pairs, pack, TEST
from fit import images, WEIGHT_HASH

TRIALS=15
WARMS=3
SEED=9166


def assignments(branch,source):
    if branch=="packing":
        return [(h,n,"pairs",seed,["byte","packed"]) for h in (7,8,9)
                for n in (1024,8192) for seed in (5521,6659)]
    rows=read(source/"confirm_small/selection.csv")
    jobs=[]
    for h in (7,8,9):
        for kind in ("pairs","stride"):
            for seed in (1531,1621):
                plans={r["selected"] for r in rows if r["kind"]==kind and
                       int(r["h"])==h and int(r["seed"])==seed}
                if not plans:
                    raise RuntimeError("Run confirmation analysis first")
                jobs.append((h,8192,kind,seed,sorted({"byte","packed"}|plans)))
    return jobs


def case(model,job):
    h,n,kind,seed,_=job
    ids,_=pairs(model["labels"][TEST],n,seed)
    ids=ids.astype(np.int32)
    if kind=="stride":
        tmp=ids.reshape(-1,256,4)
        tmp[:,128:]=tmp[:,:128]
    codes=pack(model["codes"][TEST],h)[ids]
    expected=(score(codes,model[f"f{h}"],h)%(1<<26)).astype(np.int32)
    return ids,codes,expected


def graph(torch,fn):
    for _ in range(3):
        fn()
    torch.cuda.synchronize()
    g=torch.cuda.CUDAGraph()
    g.capture_begin()
    output=fn()
    g.capture_end()
    g.replay()
    torch.cuda.synchronize()
    return g,output


def make_encoder(torch,model,weights,bits=64):
    dtype=torch.float32 if bits==32 else torch.float64
    def tensor(a):
        return torch.from_numpy(a).to("cuda",dtype=dtype)
    params={k:tensor(weights[k]) for k in weights}
    normals=tensor(model["normals"].reshape(27,128))
    cuts=tensor(model["cuts"]).flatten()
    offset=torch.arange(3,device="cuda",dtype=torch.int64)*511

    def encode(x,h):
        z=(x.to(dtype)/255-.1307)/.3081
        for i in (1,3):
            z=torch.relu(torch.nn.functional.linear(z,params[f"{i}.weight"],params[f"{i}.bias"]))
        p=torch.nn.functional.linear(z,normals).reshape(-1,3,9)
        idx=torch.zeros((len(x),3),device="cuda",dtype=torch.int64)
        for level in range(h):
            cut=cuts[idx+offset+((1<<level)-1)]
            idx=2*idx+(p[:,:,level]>cut)
        return (idx[:,0]|(idx[:,1]<<h)|(idx[:,2]<<(2*h))).to(torch.int32)
    return encode


def cache(torch,encoder,x,h,model,rows):
    full=torch.from_numpy(x).cuda()
    g,cache_codes=graph(torch,lambda:encoder(full,h))
    reference=pack(model["codes"][TEST],h)
    np.testing.assert_array_equal(cache_codes.cpu().numpy(),reference)
    start,end=(torch.cuda.Event(enable_timing=True) for _ in range(2))
    stored=cache_codes.clone()
    torch.cuda.synchronize()
    for trial in range(TRIALS):
        start.record()
        g.replay()
        end.record()
        end.synchronize()
        rows.append(dict(h=h,trial=trial,images=len(x),bytes=4*len(x),codes_sha=sha(reference),
                         gpu_us=round(start.elapsed_time(end)*1000,6)))
    g.reset()
    return stored


def measure(torch,mod,encoder,cache_codes,imgs,model,job,k,mode,rng):
    h,n,kind,seed,plans=job
    ids,codes,expected=case(model,job)
    raw=imgs[ids.reshape(-1)] if mode=="images" else ids.reshape(-1)
    host_in=torch.from_numpy(raw).pin_memory()
    host_out=torch.empty((n,),dtype=torch.int32,pin_memory=True)
    device=host_in.cuda()
    y=torch.empty(n,device="cuda",dtype=torch.int32)
    torch.cuda.synchronize()
    torch.cuda.reset_peak_memory_stats()
    base=torch.cuda.memory_allocated()

    def frontend():
        u=encoder(device,h) if mode=="images" else torch.index_select(cache_codes,0,device)
        return u.reshape(n,4)

    pre,x=graph(torch,frontend)
    np.testing.assert_array_equal(x.cpu().numpy(),codes)
    front_peak=torch.cuda.max_memory_allocated()-base
    f=model[f"f{h}"]
    byte=torch.from_numpy(f).cuda()
    packed=torch.from_numpy(f[:,:,::2]|(f[:,:,1::2]<<4)).cuda()
    graphs={}
    checks=[]
    for p in plans:
        table=byte if p=="byte" else packed
        g,_=graph(torch,lambda:mod.launch(p,x,table,y))
        y.fill_(-1)
        pre.replay()
        g.replay()
        actual=y.cpu().numpy()
        np.testing.assert_array_equal(actual,expected)
        checks.append(dict(case=k,mode=mode,plan=p,ids_sha=sha(ids),codes_sha=sha(codes),
                        scores_sha=sha(actual),input_bytes=raw.nbytes,output_bytes=4*n,
                        frontend_peak_increment=front_peak))
        graphs[p]=g
    start,end=(torch.cuda.Event(enable_timing=True) for _ in range(2))
    times=[]
    for trial in range(-WARMS,TRIALS):
        for position,p in enumerate(rng.permutation(plans)):
            begin=ns()
            device.copy_(host_in,non_blocking=True)
            start.record()
            pre.replay()
            graphs[p].replay()
            end.record()
            host_out.copy_(y,non_blocking=True)
            torch.cuda.current_stream().synchronize()
            wall=(ns()-begin)/1000
            if trial>=0:
                times.append(dict(case=k,mode=mode,trial=trial,pos=position,plan=p,
                    gpu_us=round(1000*start.elapsed_time(end),6),host_us=round(wall,3)))
            np.testing.assert_array_equal(host_out.numpy(),expected)
    for g in graphs.values():
        g.reset()
    pre.reset()
    return times,checks


def collect(branch,data,source,out,bits):
    import torch
    import hashlib
    from device import Module,hardware
    out.mkdir(exist_ok=True,parents=True)
    torch.cuda.set_device(0)
    torch.set_float32_matmul_precision("highest")
    info=hardware()
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    raw,labels=images(data)
    x=raw[60000:].copy()
    assert np.array_equal(labels[60000:],model["labels"][TEST])
    path=ROOT/"atg_gpu/weights/mlp.npz"
    assert hashlib.sha256(path.read_bytes()).hexdigest()==WEIGHT_HASH
    jobs=assignments(branch,source)
    rng=np.random.default_rng(SEED)
    cases=[(i,mode) for i in range(len(jobs)) for mode in ("images","catalog")]
    rng.shuffle(cases)
    rows,checks,costs=[],[],[]
    stream=torch.cuda.Stream()
    with torch.inference_mode(),torch.cuda.stream(stream):
        with np.load(path,allow_pickle=False) as weights:
            encoder=make_encoder(torch,model,weights,bits)
        modules={h:Module(h,info,branch=="planning") for h in (7,8,9)}
        try:
            catalog={h:cache(torch,encoder,x,h,model,costs) for h in modules}
            for j,(i,mode) in enumerate(cases):
                h=jobs[i][0]
                t,c=measure(torch,modules[h],encoder,catalog[h],x,model,jobs[i],i,mode,rng)
                rows.extend(t)
                checks.extend(c)
                if (j+1)%4==0:
                    print(branch,j+1,"of",len(cases),flush=True)
        finally:
            for m in modules.values():
                m.close()
    info.update(branch=branch,trials=TRIALS,warmups=WARMS,order=SEED)
    if bits==32:
        info["encoder_bits"]=bits
    (out/"hardware.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8",newline="\n")
    save_csv(out/"events.csv",rows)
    save_csv(out/"checks.csv",checks)
    save_csv(out/"catalog.csv",costs)


def analyze(branch,source,src,out,bits):
    metadata=json.loads((src/"hardware.json").read_text(encoding="utf8"))
    assert metadata.get("encoder_bits",64)==bits and metadata["branch"]==branch
    jobs=assignments(branch,source)
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    rng=np.random.default_rng(SEED)
    cases=[(i,mode) for i in range(len(jobs)) for mode in ("images","catalog")]
    rng.shuffle(cases)
    events=read(src/"events.csv")
    checks=read(src/"checks.csv")
    reports=read(src/"catalog.csv")
    assert len(reports)==3*TRIALS
    for r in reports:
        assert r["codes_sha"]==sha(pack(model["codes"][TEST],int(r["h"])))
    assert len(checks)==sum(2*len(job[-1]) for job in jobs) and len(events)==TRIALS*len(checks)
    cases_by_id={(int(a["case"]),a["mode"],a["plan"]):a for a in checks}
    ix=0
    result=[]
    for k,mode in cases:
        h,n,kind,seed,plans=jobs[k]
        ids,codes,expected=case(model,jobs[k])
        buf={p:[] for p in plans}
        for trial in range(-WARMS,TRIALS):
            for pos,p in enumerate(rng.permutation(plans)):
                if trial>=0:
                    event=events[ix]
                    ix+=1
                    assert (int(event["case"]),event["mode"],int(event["trial"]),int(event["pos"]),event["plan"])==(
                        k,mode,trial,pos,p)
                    buf[p].append([float(event["gpu_us"]),float(event["host_us"])])
        for p in plans:
            r=cases_by_id[k,mode,p]
            assert (r["ids_sha"],r["codes_sha"],r["scores_sha"])==(sha(ids),sha(codes),sha(expected))
            assert int(r["input_bytes"])==n*4*(784 if mode=="images" else 4)
            assert int(r["output_bytes"])==n*4
            times=np.asarray(buf[p])
            assert np.isfinite(times).all() and times.min()>0
            ref=np.asarray(buf["byte" if branch=="packing" else "packed"])
            med,lo,hi=intervals(ref[:,0]/times[:,0])
            w,l,u=intervals(ref[:,1]/times[:,1])
            result.append(dict(case=k,h=h,n=n,kind=kind,seed=seed,mode=mode,plan=p,
                           gpu_us=np.median(times[:,0]),host_us=np.median(times[:,1]),
                           gpu_ratio=med,lo=lo,hi=hi,host_ratio=w,host_lo=l,host_hi=u,
                           host_Mqps=round(n/np.median(times[:,1]),6)))
    save_csv(out/"summary.csv",result)
    print(branch,len(events),"neural observations,",len(checks),"checks")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("branch",choices=["packing","planning"])
    parser.add_argument("--data",type=Path)
    parser.add_argument("--source",type=Path,default=ROOT/"planning/results")
    parser.add_argument("--folder",type=Path)
    parser.add_argument("--bits",type=int,default=64,choices=[32,64])
    parser.add_argument("--verify",action="store_true")
    a=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    sub="neural32" if a.bits==32 else "neural"
    if a.verify:
        src=a.folder or ROOT/a.branch/sub
        with tempfile.TemporaryDirectory() as tmp:
            analyze(a.branch,a.source,src,Path(tmp),a.bits)
            assert (src/"summary.csv").read_bytes()==(Path(tmp)/"summary.csv").read_bytes()
    else:
        if not a.data:
            parser.error("Pass --data with the original four MNIST files")
        dst=a.folder or ROOT/"rerun"/a.branch/sub
        collect(a.branch,a.data,a.source,dst,a.bits)
        analyze(a.branch,a.source,dst,dst,a.bits)
