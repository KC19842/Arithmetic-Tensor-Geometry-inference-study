"""Supplement. Exact half-batch reuse compared to whole-batch caching.

This is a separate experiment. It does not enter the primary bootstrap.
"""
import argparse, copy, json, random
from collections import OrderedDict
from pathlib import Path
import numpy as np
import torch
from torch import nn
from atg_gpu import digits
from analyze import estimate, write, RESAMPLES
from run_study import run_stream, report_metrics, save, hashed, utc
from conventional import build, capture
from metrics import profile
from quality import evaluate
from reuse import Runner
import modes, workloads

HOME=Path(__file__).resolve().parent
COUNT,ROUNDS=16,15

class HiddenCache:
    """Cache exact prefix results on the device. Each instance owns a frozen plan.

    Every request has a fixed CPU FP32 shape. Prefix outputs must be owned
    by the caller, as with _Replay. The suffix is evaluated on the whole batch.
    """
    def __init__(self,prefix,suffix,capacity=8,device='cuda'):
        self.prefix=prefix
        self.suffix=suffix
        self.capacity=capacity
        self.device=device
        self.clear()

    def clear(self):
        self.recent=OrderedDict()
        self.hits=self.misses=self.payload=0

    def part(self,x):
        if self.capacity:
            key=x.numpy().tobytes()
            if key in self.recent:
                self.hits+=1
                self.recent.move_to_end(key)
                return self.recent[key]
        self.misses+=1
        y=self.prefix(x.to(self.device))
        if self.capacity:
            if len(self.recent)==self.capacity:
                old,tensor=self.recent.popitem(last=False)
                self.payload-=len(old)+tensor.nbytes
            self.recent[key]=y
            self.payload+=len(key)+y.nbytes
        return y

    def __call__(self,x):
        parts=[self.part(block) for block in x.chunk(2)]
        return self.suffix(torch.cat(parts)).cpu()

class HalfLogits(Runner):
    """Cache whole predictions for independent halves, reassemble on host."""
    def __call__(self,x):
        return torch.cat([Runner.__call__(self,block) for block in x.chunk(2)])

def stream(data,seed,batch,sliding):
    x,y=data
    step=batch//2 if sliding else batch
    indices=torch.randperm(len(y),generator=torch.Generator().manual_seed(seed))
    segments=[indices[i*step:i*step+batch] for i in range(COUNT)]
    return [(x[g].contiguous(),y[g].contiguous()) for g in segments]

@torch.no_grad()
def run(seed,batch,data,cal,raw,stats,ratios):
    model=modes.load('modes','cuda')
    funcs,plans,_=build(model,'modes',batch,cal,seed)
    paths=plans['strategies']
    methods={a:Runner(funcs[p['key']],p['capacity']) for a,p in paths.items()}
    # Freeze the same conventional order as E across all split methods.
    net=copy.copy(model)
    net.order=tuple(map(int,paths['E']['order']))
    x=cal[0][:batch//2].cuda()
    prefix=copy.copy(net)
    prefix._modules=net._modules.copy()
    prefix.tail=nn.Identity()
    z=torch.cat([prefix(x),prefix(x)])
    f,ft,fp=capture(prefix,x)
    g,gt,gp=capture(net.tail,z)
    h,ht,hp=capture(net,x)
    methods.update(Split=HiddenCache(f,g,0),Hidden=HiddenCache(f,g,8),
                   Halves=HalfLogits(h,0),Logits=HalfLogits(h,8))
    pre=profile(prefix,x,graph_io=True)
    post=profile(net.tail,z,graph_io=True)
    full=profile(net,x,graph_io=True)
    assert not any(p['unknown_flop_ops'] for p in [pre,post,full])
    rng=random.Random(seed+batch)
    cases=['sliding','disjoint']
    rng.shuffle(cases)
    for case in cases:
        requests=stream(data,seed+batch,batch,case=='sliding')
        tags=dict(seed=seed,batch=batch,workload=case)
        truth=torch.cat([model(x.cuda()).cpu() for x,_ in requests])
        labels=torch.cat([y for _,y in requests])
        digest=workloads.digest(requests)
        order=list(methods)
        rng.shuffle(order)
        times={a:[] for a in order}
        meta={}
        for a in order:
            runner=methods[a]
            for _ in range(2):
                run_stream(runner,requests)
            runner.clear()
            torch.cuda.reset_peak_memory_stats()
            initial=torch.cuda.memory_allocated()
            res,_=run_stream(runner,requests)
            peak=torch.cuda.max_memory_allocated()-initial
            check=evaluate(torch.cat(res),truth,labels)
            if not check['passed']: raise ArithmeticError((tags,a,check))
            if a in paths:
                costs=report_metrics(plans,a,runner,COUNT,peak)
                plan=paths[a]
                code=plan['order']
                graph_ms=plans['paths'][plan['key']]['capture_ms']
                setup_ms=plan['setup_ms']
                geo=plan['geo']
            else:
                mode=a in ('Split','Hidden')
                first=pre if mode else full
                n=runner.misses/COUNT
                costs=dict(hit_rate=runner.hits/(2*COUNT),cache_payload_bytes=runner.payload,
                           peak_bytes=peak,graph_live_bytes=fp+gp if mode else hp,
                           parameter_bytes=sum(t.nbytes for t in net.parameters()),
                           hardware_dram_bytes=None,h2d_bytes=x.nbytes*n,
                           d2h_bytes=post['output_bytes'] if mode else full['output_bytes']*n)
                for k in ('flops','operators','read_bytes','write_bytes'):
                    join=1 if k=='operators' else 0 if k=='flops' else z.nbytes
                    costs[k]=first[k]*n+(post[k]+join if mode else 0)
                code=paths['E']['order']
                graph_ms=ft+gt if mode else ht
                setup_ms=None  # no separate full-model validation timer for diagnostic split paths
                geo=None
            expected=15 if case=='sliding' and a in ('Hidden','Logits') else 0
            assert runner.hits==expected
            meta[a]=dict(**tags,arm=a,order=code,trace=digest,graph_capture_ms=graph_ms,
                         setup_ms=setup_ms,geo=geo,**costs,**check)
            runner.clear()
        for i in range(ROUNDS):
            rng.shuffle(order)
            for position,a in enumerate(order):
                runner=methods[a]
                res,ms=run_stream(runner,requests)
                check=evaluate(torch.cat(res),truth,labels)
                if not check['passed']: raise ArithmeticError((tags,a,check))
                raw.append(dict(**tags,arm=a,trial=i,position=position,ms=ms,hits=runner.hits,
                                misses=runner.misses,**check))
                times[a].append(ms)
                runner.clear()
        idx=np.random.default_rng(seed+batch).integers(0,ROUNDS,size=(RESAMPLES,ROUNDS))
        for a in methods:
            times[a]=np.array(times[a])
            (ms,lo,hi),_=estimate(times[a],idx)
            stats.append(dict(**meta[a],ms=ms,lo=lo,hi=hi,ips=1000*batch/ms))
        for c in 'Split/Hidden Halves/Logits E/Hidden E/Logits E/D A/B A/C D-G/D D-cache/D'.split():
            a,b=c.split('/')
            (ratio,lo,hi),_=estimate(times[a]/times[b],idx)
            ratios.append(dict(**tags,contrast=c,ratio=ratio,lo=lo,hi=hi))
        print(tags,'passed',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=modes.DATA)
    p.add_argument('--out',type=Path,default=HOME/'results'/'reuse')
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    torch.set_num_threads(1)
    torch.backends.cudnn.conv.fp32_precision='ieee'
    torch.backends.cudnn.benchmark=False
    torch.set_float32_matmul_precision('highest')
    raw,summary,ratios=[],[],[]
    data=digits.dataset(args.data,'cpu')
    cal=[v[-1000:].clone() for v in digits.dataset(args.data,'cpu',True)]
    tasks=[(s,b) for s in (43167,81493) for b in (16,64)]
    random.Random(933).shuffle(tasks)
    state=dict(start=utc(),device=torch.cuda.get_device_name(),torch=str(torch.__version__),
               sha256=hashed(modes.WEIGHTS),requests=COUNT,rounds=ROUNDS,warmup=2,tasks=tasks)
    for seed,batch in tasks:
        torch.manual_seed(seed)
        run(seed,batch,data,cal,raw,summary,ratios)
        torch.cuda.empty_cache()
    write(args.out/'trials.csv',raw)
    write(args.out/'summary.csv',summary)
    write(args.out/'comparisons.csv',ratios)
    save(args.out/'run.json',dict(**state,finished=utc()))

if __name__=='__main__':
    main()
