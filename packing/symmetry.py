"""Lossless triangular compression for symmetric tables. A separate engineering arm."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter_ns as ns
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"phase2"))
from cases import (ROOT, np, prepare, score, sha, read, save_csv, TRIALS, SELECTION)
from evidence import intervals

ORDER=6823
PLANS=("byte","packed","triangular","blocked")
DEPTHS=(7,8,9,10)


def tasks():
    return [(h,n,pattern,s) for h in DEPTHS for n in (65536,262144)
            for pattern in (("pairs","uniform","anchor") if h!=10 else ("repeat256","uniform","anchor"))
            for s in (379,631)]


def create(model,job):
    h,n,pattern,s=job
    if h<10:
        return prepare(model,*job)
    d=1<<h
    rng=np.random.default_rng(10_162)
    m=rng.integers(1,16,(3,d,d),dtype=np.uint8)
    f=np.tril(m)+np.tril(m,-1).transpose(0,2,1)
    x=np.random.default_rng(s).integers(1<<(3*h),size=(n,4),dtype=np.int32)
    if pattern=="anchor":
        x[:,:2]=x[0,:2].copy()
    if pattern=="repeat256":
        x=np.tile(x[:256],(n//256,1))
    packed=f[:,:,::2]|(f[:,:,1::2]<<4)
    expected=(score(x,f,h)%(1<<26)).astype(np.int32)
    return x,f,packed,expected


def fold(f,side):
    if (side not in (1,16) or f.ndim!=3 or f.dtype!=np.uint8 or f.shape[0]!=3 or
            f.shape[1]!=f.shape[2] or f.shape[1] not in (128,256,512,1024) or
            f.min()<1 or f.max()>15 or not np.array_equal(f,f.transpose(0,2,1))):
        raise ValueError("Requires three symmetric nibble-valued matrices")
    d=f.shape[1]
    n=d//side
    r,c=np.tril_indices(n)
    tiles=f.reshape(3,n,side,n,side).transpose(0,1,3,2,4)
    z=tiles[:,r,c].reshape(3,-1)
    return np.ascontiguousarray(z[:,::2]|(z[:,1::2]<<4))


def check_fold(f,side):
    a=fold(f,side)
    n=f.shape[1]
    assert a.shape==(3,n*(n+side)//4)
    row,col=np.ogrid[:n,:n]
    u,v=np.maximum(row,col),np.minimum(row,col)
    t=u//side
    off=(t*(t+1)//2+v//side)*side*side+(u%side)*side+v%side
    for i in range(3):
        actual=(a[i,off>>1]>>(4*(off&1)))&15
        np.testing.assert_array_equal(actual,f[i])
    bad=f.copy()
    bad[0,0,1]=(int(f[0,0,1])%15)+1
    try:
        fold(bad,side)
    except ValueError:
        return
    raise AssertionError("Asymmetric input accepted")


def collect(out,jobs=None,builder=create,order=ORDER,depths=DEPTHS):
    import torch
    from device import hardware, Module
    from run import measure
    torch.cuda.set_device(0)
    torch.empty(1,device="cuda")
    info=hardware()
    out.mkdir(parents=True,exist_ok=True)
    mods={h:Module(h,info,False,fold=True) for h in depths}
    for h,mod in mods.items():
        (out/f"compiler{h}.txt").write_text(mod.log,encoding="utf8",newline="\n")
    save_csv(out/"resources.csv",[m for module in mods.values() for m in module.meta.values()])
    info.update(order=order,compile_ms={h:m.compile_ms for h,m in mods.items()})
    (out/"hardware.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8",newline="\n")
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    if jobs is None:
        jobs=tasks()
    rng=np.random.default_rng(order)
    times,checks,conversion=[],[],[]
    stream=torch.cuda.Stream()
    try:
        for h in depths:
            f=create(model,(h,1024,"uniform",379))[1]
            for side in (1,16):
                check_fold(f,side)
            makers=dict(packed=lambda:f[:,:,::2]|(f[:,:,1::2]<<4),triangular=lambda:fold(f,1),blocked=lambda:fold(f,16))
            proc=np.random.default_rng(672)
            for trial in range(-3,15):
                for key in proc.permutation(list(makers)):
                    start=ns()
                    z=makers[key]()
                    elapsed=ns()-start
                    if trial>=0:
                        conversion.append(dict(h=h,trial=trial,plan=key,us=elapsed/1000,bytes=z.nbytes))
        with torch.cuda.stream(stream):
            for j,i in enumerate(rng.permutation(len(jobs))):
                job=jobs[i]
                data=builder(model,job)
                layouts={"triangular":fold(data[1],1),"blocked":fold(data[1],16)}
                a,b=measure(mods[job[0]],data,rng,stream,int(i),layouts)
                times.extend(a)
                checks.extend(b)
                if (j+1)%8==0:
                    print(j+1,"of",len(jobs),flush=True)
    finally:
        for mod in mods.values():
            mod.close()
    for name,values in (("conversion",conversion),("events",times),("checks",checks)):
        save_csv(out/(name+".csv"),values)


def analyze(src,out,jobs=None,builder=create,order=ORDER,depths=DEPTHS):
    if jobs is None:
        jobs=tasks()
    rng=np.random.default_rng(order)
    obs=read(src/"events.csv")
    checks=read(src/"checks.csv")
    hashes={(int(v["case"]),v["plan"]):v for v in checks}
    assert len(hashes)==len(checks)==len(jobs)*len(PLANS)
    conv=read(src/"conversion.csv")
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    p=0
    rows=[]
    for h in depths:
        f=create(model,(h,1024,"uniform",379))[1]
        for side in (1,16):
            check_fold(f,side)
    for i in rng.permutation(len(jobs)):
        job=jobs[i]
        h,n,pattern,seed=job
        x,f,_,expected=builder(model,job)
        fingerprint=(sha(x),sha(f),sha(expected))
        buf={m:[] for m in PLANS}
        for trial in range(-3,TRIALS):
            for slot,name in enumerate(rng.permutation(PLANS)):
                if trial>=0:
                    v=obs[p]
                    p+=1
                    assert (int(v["case"]),int(v["trial"]),int(v["pos"]),v["plan"])==(i,trial,slot,name)
                    if trial>=SELECTION:
                        buf[name].append([float(v["us"]),float(v["host_us"])])
        for name in PLANS:
            k=hashes[i,name]
            assert (k["input_hash"],k["table_hash"],k["output_hash"])==fingerprint
            a=np.asarray(buf[name])
            assert np.isfinite(a).all() and a.min()>0
            req=[r for r in conv if int(r["h"])==h and r["plan"]==name]
            if name!="byte":
                assert len(req)==15
            size=f.nbytes if name=="byte" else int(req[0]["bytes"])
            med=0 if not req else np.median([float(r["us"]) for r in req])
            ref=np.asarray(buf["packed"])
            ratio,lo,hi=intervals(ref[:,0]/a[:,0])
            host,low,high=intervals(ref[:,1]/a[:,1])
            rows.append(dict(case=i,h=h,n=n,kind=pattern,seed=seed,plan=name,bytes=size,
                        conversion_us=med,gpu_us=np.median(a[:,0]),host_us=np.median(a[:,1]),
                        packed_over_plan=ratio,lo=lo,hi=hi,host_ratio=host,host_lo=low,host_hi=high))
    assert p==len(obs)
    save_csv(out/"summary.csv",rows)
    print("Symmetry",len(hashes),"output checks,",len(obs),"timed observations")
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder",type=Path)
    parser.add_argument("--verify",action="store_true")
    a=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        src=a.folder or ROOT/"packing/symmetry"
        with TemporaryDirectory() as tmp:
            analyze(src,Path(tmp))
            assert (src/"summary.csv").read_bytes()==(Path(tmp)/"summary.csv").read_bytes()
    else:
        dst=a.folder or ROOT/"rerun/packing/symmetry"
        collect(dst)
        analyze(dst,dst)
