"""Optional GPU memory diagnostics. Includes event boundaries and dispatch."""
import argparse
from device import C, P, I, ref, ok, hardware, Module, torch
from cases import ROOT, Path, np, save_csv


def run(out):
    out.mkdir(parents=True,exist_ok=True)
    torch.cuda.set_device(0)
    torch.empty(1,device="cuda")
    info=hardware()
    m=Module(8,info,False,True)
    fn=P()
    ok(m.cu.cuModuleGetFunction(ref(fn),m.module,b"chase"))
    sizes=[16384,1<<22,1<<27]
    steps=65536
    rng=np.random.default_rng(314)
    buffers={}
    result=torch.empty(1,device="cuda",dtype=torch.int32)
    dst=torch.empty((1<<25,),device="cuda",dtype=torch.int32)
    for size in sizes:
        order=np.arange(size//4,dtype=np.int32)
        rng.shuffle(order)
        data=np.empty_like(order)
        data[order]=np.roll(order,-1)
        expected=order[(np.argmin(order)+steps)%len(order)]
        buffers[size]=(torch.from_numpy(data).cuda(),int(expected))
    events=[torch.cuda.Event(enable_timing=True) for _ in range(2)]
    rows=[]
    for trial in range(-3,15):
        for k in rng.permutation(4):
            size=sizes[min(k,2)]
            data,index=buffers[size]
            vals=(P(data.data_ptr()),P(result.data_ptr()),I(steps))
            params=(P*3)(*(C.addressof(v) for v in vals))
            events[0].record()
            if k==3:
                dst.copy_(data)
            else:
                ok(m.cu.cuLaunchKernel(fn,1,1,1,1,1,1,0,P(torch.cuda.current_stream().cuda_stream),params,None))
            events[1].record()
            events[1].synchronize()
            us=1000*events[0].elapsed_time(events[1])
            if k!=3:
                assert result.item()==index
            if trial>=0:
                rows.append(dict(trial=trial,operation="copy" if k==3 else "chain",bytes=size,
                                 accesses=0 if k==3 else steps,us=round(us,6)))
    assert torch.equal(dst,buffers[sizes[-1]][0])
    m.close()
    save_csv(out/"memory.csv",rows)
    for k in range(4):
        us=np.median([r["us"] for r in rows if r["bytes"]==sizes[min(k,2)] and
                      r["operation"]==("copy" if k==3 else "chain")])
        print(k,round(1000*us/steps if k!=3 else 2*sizes[-1]/(1000*us),3))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=ROOT/"rerun")
    run(p.parse_args().out)
