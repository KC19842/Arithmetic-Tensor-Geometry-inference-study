"""Cold and hot cost of compiling a tile profile for possible widths.

A profile is one CUDA-event latency observation per uncached distinct K.
PyTorch and NumPy are used only for this experiment. This script never
constructs a full table and does not assume these features solve retrieval.
"""
import csv, hashlib, json, random, subprocess, platform, time, argparse
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import torch
from bounds import proposals, widths, reject, square
from certificates import witness,branch_ceiling,enclose_exp,roots_at

HERE=Path(__file__).resolve().parent
M,N=32,8
SEEDS=(18337,41047)
ARMS='RFSC'
PANELS=['tight','loose','shared']
WARM=3
ROUNDS=21

def verified_widths(items):
    """Recheck every incremental skip, charging all integer work within the panel."""
    for cache in (branch_ceiling,enclose_exp,roots_at):
        cache.cache_clear()
    keep=set()
    for p in items:
        if reject(p,'F'): continue
        if square(p) and witness(p) is not None: continue
        keep.add(p.m+p.v)
    return keep

def utc():
    return datetime.now(timezone.utc).isoformat()

def save(folder,name,rows):
    with (folder/name).open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

class Tiles:
    def __init__(self,seed,n,backend='torch',verify=False):
        self.verify=verify
        self.maxk=3*(1<<n)
        # Signed small integers keep every partial dot product and sum in int32.
        assert 64*self.maxk<2**31
        g=torch.Generator(device='cuda').manual_seed(seed+n)
        def buffer(rows):
            return torch.randint(-8,9,(rows*self.maxk,),device='cuda',
                                 dtype=torch.int8,generator=g)
        self.x=buffer(M)
        self.y=buffer(N)
        self.out=torch.empty((M,N),device='cuda',dtype=torch.int32)
        self.fast=None
        if backend=='splitk':
            from splitk import SplitK
            self.fast=SplitK(self.maxk)
        self.events={k:(torch.cuda.Event(enable_timing=True),
                        torch.cuda.Event(enable_timing=True)) for k in self.shapes(n)}
        for start,stop in self.events.values():
            start.record()
            stop.record()
        torch.cuda.synchronize()
    @staticmethod
    def shapes(n):
        return [j*(1<<n)//4 for j in range(2,13)]
    def views(self,k):
        return self.x[:M*k].view(M,k), self.y[:N*k].view(N,k)
    def score(self,k):
        if self.fast is not None:
            return self.fast(self.x,self.y,self.out,k)
        a,b=self.views(k)
        torch._int_mm(a,b.T,out=self.out)
        return self.out.bitwise_and_(255)
    def check(self,seed,n):
        # Independently check corners of the actual large tiles and every cell
        # of a smaller tile. The decoder returns an integer in half-unit codes.
        for k in [1024,*self.shapes(n)]:
            a,b=self.views(k)
            got=self.score(k).cpu().numpy().copy()
            probes=[(i,j) for i in range(M) for j in range(N)] if k==1024 else [(0,0),(M-1,N-1)]
            wrapped=0
            for i,j in probes:
                left=a[i].cpu().numpy()
                right=b[j].cpu().numpy()
                # Use the actual two separate dot products as the reference.
                cut=3*k//8
                def dot(u,v): return int(np.einsum('i,i->',u,v,dtype=np.int64))
                raw=dot(left[:cut],right[:cut])+dot(left[cut:],right[cut:])
                if raw%256!=int(got[i,j]):
                    raise ArithmeticError((seed,n,k,i,j,raw,got[i,j]))
                wrapped+=int(raw!=int(got[i,j]))
            yield dict(seed=seed,n=n,k=k,checked=len(probes),wrapped=wrapped,
                       sha256=hashlib.sha256(got.tobytes()).hexdigest())
    def calibration(self,items,arm,permutation,prior,hot,oracle):
        torch.cuda.synchronize()
        t=time.perf_counter_ns()
        if self.verify and arm=='S':
            keep=verified_widths(items)
        else:
            keep=oracle.copy() if arm=='C' else widths(items,arm)
        after=time.perf_counter_ns()
        todo=[k for k in permutation if k in keep and k not in prior]
        prof={k:prior[k] for k in keep if k in prior}
        for k in todo:
            begin,end=self.events[k]
            begin.record()
            self.score(k)
            end.record()
        # A hit on the complete profile has no GPU dependency.
        if todo:
            torch.cuda.synchronize()
        for k in todo:
            begin,end=self.events[k]
            prof[k]=begin.elapsed_time(end)
        stop=time.perf_counter_ns()
        assert set(prof)==keep and bool(todo)!=hot
        return (stop-t)/1e6,(after-t)/1e6,prof,todo

@torch.no_grad()
def run(out,backend,verify=False):
    if not torch.cuda.is_available():raise SystemExit('CUDA PyTorch required')
    torch.set_num_threads(1)
    meta=dict(start=utc(),backend=backend,inline_integer_witnesses=verify,device=torch.cuda.get_device_name(),torch=str(torch.__version__),
        python=platform.python_version(),cuda=torch.version.cuda,
        driver=subprocess.check_output(['nvidia-smi','--query-gpu=driver_version','--format=csv,noheader'],text=True).strip(),
        seeds=SEEDS,threads=1,rows=M,cols=N,q=7,b=1,rounds=ROUNDS,warmups=WARM,
        protocol_sha256=hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest())
    observations,checks,profiles=[],[],[]
    for seed in SEEDS:
        r=random.Random(seed)
        ns=[19,21]
        r.shuffle(ns)
        for n in ns:
            tile=Tiles(seed,n,backend,verify)
            checks.extend(tile.check(seed,n))
            order=tile.shapes(n)
            # Fill the true prior once. All methods can reuse the same values.
            prior={}
            for k in order:
                start,end=tile.events[k]
                start.record()
                tile.score(k)
                end.record()
                end.synchronize()
                prior[k]=start.elapsed_time(end)
            for panel in r.sample(PANELS,len(PANELS)):
                items=proposals(n,panel)
                expected={a:widths(items,a) for a in 'RFS'}
                expected['C']=expected['S']
                assert expected['S']<=expected['F']<=expected['R']
                print(seed,n,panel,{a:len(s) for a,s in expected.items()},flush=True)
                for trial in range(-WARM,ROUNDS):
                    r.shuffle(order)
                    for hot in r.sample([False,True],2):
                        for pos,arm in enumerate(r.sample(list(ARMS),len(ARMS))):
                            args=items,arm,order,prior if hot else {},hot,expected['S']
                            elapsed,plan,prof,todo=tile.calibration(*args)
                            if set(prof)!=expected[arm]: raise AssertionError('Width mismatch')
                            tags=dict(seed=seed,n=n,panel=panel,hot=int(hot),trial=trial,arm=arm)
                            observations.append(dict(**tags,position=pos,proposals=len(items),
                                elapsed_ms=elapsed,screen_ms=plan,profiles=len(prof),launched=len(todo),
                                sum_k=sum(todo),macs=M*N*sum(todo),input_bytes=(M+N)*sum(todo),
                                event_ms=sum(prof[k] for k in todo)))
                            for i,k in enumerate(todo):
                                profiles.append(dict(**tags,slot=i,k=k,event_ms=prof[k]))
            if tile.fast is not None:tile.fast.close()
            del tile
            torch.cuda.empty_cache()
    assert sum(v['wrapped'] for v in checks)>0
    save(out,'trials.csv',observations)
    save(out,'tiles.csv',profiles)
    save(out,'checks.csv',checks)
    meta['finish']=utc()
    (out/'run.json').write_text(json.dumps(meta,indent=2),encoding='utf8')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--backend',choices=['torch','splitk'],default='torch')
    p.add_argument('--verify',action='store_true',help='Recheck each incremental exclusion with outward integer bounds.')
    args=p.parse_args()
    dest=args.out
    dest.mkdir(parents=True,exist_ok=False)
    run(dest,args.backend,args.verify)
