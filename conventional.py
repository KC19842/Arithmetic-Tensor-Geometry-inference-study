"""Shared conventional front end and calibration on independent MNIST samples."""
import copy
import random
import statistics as stat
import time
from itertools import permutations
import torch
from atg_gpu.fusion import fuse_model
from atg_gpu.inference import _Replay
from atg_gpu.optimizer import measure
from planning import describe,choose,NATIVE,ARMS
from quality import evaluate
from metrics import profile

def sync():
    torch.cuda.synchronize()

def capture(model,x):
    sync()
    before = torch.cuda.memory_allocated()
    start=time.perf_counter_ns()
    fn = _Replay(model,x)
    sync()
    return fn,(time.perf_counter_ns()-start)/1e6,torch.cuda.memory_allocated()-before

def guarded(fn, batches, refs, labels):
    return evaluate(torch.cat([fn(x) for x in batches]), refs, labels)

def init_module(model,cal):
    for x in cal:
        model(x)
    sync()

@torch.no_grad()
def build(model,name,batch,data,seed):
    """Build a common physical path once for identical instructions across arms.
    Charge standalone setup to each arm as if built in isolation.
    """
    x,y=data
    cal=x[:4*batch].cuda().split(batch)
    labels=y[:4*batch].cuda()
    exemplar=cal[0]
    init_module(model,cal)
    refs=torch.cat([model(z) for z in cal])
    changes=[]
    fuse_ms=0.
    fused=model
    if name=="conv":
        sync()
        t=time.perf_counter_ns()
        fused,changes=fuse_model(model)
        init_module(fused,cal)
        fuse_ms=(time.perf_counter_ns()-t)/1e6
    cache={}
    def path(order,use_fused,graph):
        code = ''.join(map(str,order)) if order is not None else 'fixed'
        key=code+('-fold' if use_fused and changes else '')+('-graph' if graph else '-eager')
        if key not in cache:
            net=fused if use_fused else model
            if order is not None:
                net=copy.copy(net)
                net.order=order
            if graph:
                fn,capture_ms,live=capture(net,exemplar)
            else:
                fn,capture_ms,live=net,0.,0
            sync()
            start=time.perf_counter_ns()
            check=guarded(fn,cal,refs,labels)
            guard_ms=(time.perf_counter_ns()-start)/1e6
            if not check['passed']:
                raise ArithmeticError(f'Calibration failed for {key}: {check}')
            cache[key]=dict(net=net,fn=fn,graph=graph,check=check,guard_ms=guard_ms,
                capture_ms=capture_ms,graph_live_bytes=live,
                parameter_bytes=sum(t.nbytes for t in (*net.parameters(),*net.buffers())))
        return key

    # Tune B using the actual graph backend. All permutations share weights.
    scan=[]
    explore_ms=0.
    tuned=None
    if name=='modes':
        orders=list(permutations(NATIVE))
        random.Random(seed).shuffle(orders)
        sync()
        start=time.perf_counter_ns()
        keys={o:path(o,False,True) for o in orders}
        funcs={o:(lambda f=cache[k]['fn']: f(exemplar)) for o,k in keys.items()}
        observations=measure(funcs,exemplar.device,rounds=7,repeats=16,seed=seed)
        tuned=min(orders,key=lambda o:stat.median(observations[o]))
        explore_ms=(time.perf_counter_ns()-start)/1e6
        for o in orders:
            record=cache[keys[o]]
            stats=profile(record['net'],exemplar,graph_io=True)
            scan.append(dict(batch=batch,**describe(o,batch),ms=stat.median(observations[o]),
                samples=observations[o],selected=o==tuned,**stats))
    strategies={}
    for label,arm in ARMS.items():
        # Planning is tiny. Report medians of 31 independent CPU invocations.
        plan=[choose(arm,name,batch,tuned) for _ in range(31)]
        order,gate=plan[0][:2]
        gate_ms=stat.median(p[2] for p in plan) if arm.arithmetic else 0.
        select_ms=stat.median(p[3] for p in plan)
        key=path(order,arm.conventional,arm.graph)
        entry=cache[key]
        cold=entry['guard_ms']+entry['capture_ms']
        if name=='modes' and arm.rule=='tuned':
            cold=explore_ms  # includes validation and capture of the selected graph
        if arm.conventional:
            cold+=fuse_ms
        annotation=describe(order,batch) if order is not None else {}
        hypothesis = annotation.get("axes" if arm.rule=="axes" else "line")
        if 'profile' not in entry:
            entry['profile']=profile(entry['net'],exemplar,graph_io=entry['graph'])
        strategies[label]=dict(key=key,order=annotation.get('order'),geo=hypothesis,
            setup_ms=cold+select_ms+gate_ms,selector_ms=select_ms,gate_ms=gate_ms,
            gate=gate,rule=arm.rule,capacity=8 if arm.cache else 0,
            atg_planning_ms=gate_ms+(select_ms if order and arm.rule in ('line','axes') else 0))
    used={v['key'] for v in strategies.values()}
    keep={k:r for k,r in cache.items() if k in used}
    meta=dict(model=name,batch=batch,fusion_ms=fuse_ms,changes=changes,search_ms=explore_ms,
              strategies=strategies,paths={k:{a:b for a,b in r.items() if a not in ('net','fn')}
                                          for k,r in keep.items()})
    return {k:r['fn'] for k,r in keep.items()},meta,scan
