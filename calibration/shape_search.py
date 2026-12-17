"""Exploratory shape-level planner and equal-final-key experiment.

One uniform (n,b,q) per panel. Products and tolerances share physical profiles.
R,F pass on the first surviving split, trying balanced splits first. For this
shape-only objective only the loosest tolerance per split can be relevant.
An integer witness at maximal equal split covers all narrower widths.
"""
import argparse,hashlib,json,random,time
from pathlib import Path
import torch
from bounds import Proposal,proposals,margin,reject,widths
from certificates import witness,roots_at,enclose_exp,branch_ceiling
from profile_gpu import Tiles,SEEDS,PANELS,ROUNDS,WARM,save,utc
from analyze_gpu import stats

METHODS=['rank','previous','early','late']

def group(items):
    # Fixed n, b and q are validated before the timed campaign.
    groups={}
    for p in items:
        k=p.m+p.v
        # Scores and bounds are invariant under swapping the two banks.
        m=min(p.m,p.v)
        splits=groups.setdefault(k,{})
        if m not in splits or p.eps>splits[m].eps:
            splits[m]=p
    return {k:sorted(choices.values(),key=lambda p:abs(p.m-p.v))
            for k,choices in groups.items()}

def filter_shapes(groups,method):
    return {k for k,choices in groups.items() if any(not reject(p,method) for p in choices)}

def cutoff(groups,possible):
    # Independent cold decision. Charge integer arithmetic and cache fill.
    for cache in (roots_at,enclose_exp,branch_ceiling):
        cache.cache_clear()
    if not possible:return 0
    options=sorted(possible)
    p=next(iter(groups.values()))[0]
    e=max(x.eps for k in options for x in groups[k])
    low,high=0,len(options)
    # A missed certificate only retains unnecessary work. Never prune based
    # on the floating-point search alone.
    while low<high:
        mid=(low+high)//2
        half=(options[mid]+1)//2
        candidate=Proposal(p.n,half,half,p.b,p.q,e)
        if margin(candidate)>1e-10:low=mid+1
        else:high=mid
    if not low:return 0
    k=options[low-1]
    half=(k+1)//2
    if witness(Proposal(p.n,half,half,p.b,p.q,e)):
        return k
    return 0

def measured(tile,items,method,order,prior):
    torch.cuda.synchronize()
    start=time.perf_counter_ns()
    groups=group(items)
    keep=filter_shapes(groups,'R' if method=='rank' else 'F')
    boundary=0
    if method=='early':
        boundary=cutoff(groups,keep)
        keep={k for k in keep if k>boundary}
    table={k:prior[k] for k in keep if k in prior}
    jobs=[k for k in order if k in keep and k not in prior]
    for k in jobs:
        a,z=tile.events[k]
        a.record()
        tile.score(k)
        z.record()
    if jobs:
        torch.cuda.synchronize()
    for k in jobs:
        a,z=tile.events[k]
        table[k]=a.elapsed_time(z)
    device_ms=sum(table[k] for k in jobs)
    if method=='late':
        boundary=cutoff(groups,keep)
        table={k:v for k,v in table.items() if k>boundary}
    ms=(time.perf_counter_ns()-start)/1e6
    return table,jobs,boundary,device_ms,ms

def compare(rows,folder):
    index={(int(t['seed']),int(t['n']),t['panel'],int(t['hot']),int(t['trial']),t['method']):t for t in rows}
    assert len(rows)==len(index)==2304
    rng=random.Random(56237)
    output=[]
    for seed in SEEDS:
        sched=random.Random(seed+888)
        ns=[19,21]
        sched.shuffle(ns)
        for n in ns:
            order=Tiles.shapes(n)
            for panel in sched.sample(PANELS,3):
                items=proposals(n,panel)
                all_masks={a:widths(items,a) for a in 'RFS'}
                for rep in range(-WARM,ROUNDS):
                    sched.shuffle(order)
                    for hot in sched.sample([False,True],2):
                        for pos,method in enumerate(sched.sample(METHODS,len(METHODS))):
                            r=index[seed,n,panel,int(hot),rep,method]
                            target=all_masks[dict(rank='R',previous='F',late='S',early='S')[method]]
                            launched=all_masks['F'] if method=='late' else target
                            assert int(r['position'])==pos and float(r['ms'])>0
                            assert json.loads(r['keys'])==sorted(target)
                            assert json.loads(r['launched'])==([] if hot else [k for k in order if k in launched])
                            if method in ('early','late'):
                                assert int(r['cutoff'])==max(all_masks['F']-all_masks['S'],default=0)
                for hot in (0,1):
                    idx=[rng.choices(range(ROUNDS),k=ROUNDS) for _ in range(4000)]
                    times={m:[float(index[seed,n,panel,hot,r,m]['ms']) for r in range(ROUNDS)]
                           for m in METHODS}
                    for ref in ('rank','previous','late'):
                        a,b=times[ref],times['early']
                        ratio,lo,hi=stats([x/y for x,y in zip(a,b)],idx)
                        output.append(dict(seed=seed,n=n,panel=panel,hot=hot,contrast=ref+'/early',
                            reference_ms=stats(a,idx)[0],early_ms=stats(b,idx)[0],
                            ratio=ratio,lo=lo,hi=hi))
    save(folder,'comparisons.csv',output)

@torch.no_grad()
def run(folder):
    if not __debug__:raise ValueError('Use Python without -O')
    torch.set_num_threads(1)
    meta=dict(device=torch.cuda.get_device_name(),start=utc(),torch=str(torch.__version__),
              cuda=torch.version.cuda,seeds=SEEDS,rounds=ROUNDS,warmup=WARM,
              source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    rows=[]
    for seed in SEEDS:
        r=random.Random(seed+888)
        ns=[19,21]
        r.shuffle(ns)
        for n in ns:
            tile=Tiles(seed,n,'splitk')
            order=tile.shapes(n)
            prior={}
            for k in order:
                start,end=tile.events[k]
                start.record()
                tile.score(k)
                end.record()
                end.synchronize()
                prior[k]=start.elapsed_time(end)
            for panel in r.sample(PANELS,3):
                items=proposals(n,panel)
                assert len({(p.n,p.b,p.q) for p in items})==1
                for trial in range(-WARM,ROUNDS):
                    r.shuffle(order)
                    for hit in r.sample([False,True],2):
                        for pos,method in enumerate(r.sample(METHODS,len(METHODS))):
                            table,jobs,boundary,device,ms=measured(tile,items,method,order,prior if hit else {})
                            rows.append(dict(seed=seed,n=n,panel=panel,hot=int(hit),trial=trial,position=pos,
                                method=method,keys=json.dumps(sorted(table)),launched=json.dumps(jobs),
                                cutoff=boundary,device_ms=device,ms=ms))
                print(seed,n,panel,flush=True)
            tile.fast.close()
            del tile
            torch.cuda.empty_cache()
    save(folder,'trials.csv',rows)
    meta['finish']=utc()
    (folder/'run.json').write_text(json.dumps(meta,indent=2),encoding='utf8')
    compare(rows,folder)

if __name__=='__main__':
    cmd=argparse.ArgumentParser(description=__doc__)
    cmd.add_argument('--out',type=Path,required=True)
    folder=cmd.parse_args().out
    folder.mkdir(parents=True,exist_ok=False)
    run(folder)
