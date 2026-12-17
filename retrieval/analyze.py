"""CPU-only audit and paired bootstrap using the archived class predictions."""
import csv, json, hashlib, argparse, math, random
from pathlib import Path
import numpy as np
from model import SEEDS, PANELS, METHODS, N_BITS, WARM, ROUNDS, STEPS, BATCH, stream, sparse, room
from audit import run as math_audit

ROOT=Path(__file__).resolve().parent

def read(folder,name):
    with (folder/(name+'.csv')).open(newline='') as f:
        return list(csv.DictReader(f))

def save(folder,name,data):
    with (folder/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def check_math():
    summary,records=math_audit()
    assert summary==json.loads((ROOT/'results/checks.json').read_text())
    assert [{k:str(v) for k,v in row.items()} for row in records]==read(ROOT/'results','decisions')

def stats(a,samples):
    # Indices are shared across arms of the same randomization block.
    medians=np.sort(np.median(a[samples],axis=1))
    return float(np.median(a)),float(medians[99]),float(medians[3899])

def score(folder):
    if not __debug__:raise RuntimeError('Use Python without -O')
    check_math()
    meta=json.loads((folder/'run.json').read_text())
    assert all(sha(ROOT/name)==h for name,h in meta['source'].items())
    assert meta['seeds']==list(SEEDS) and meta['panels']==list(PANELS)
    assert (meta['batch'],meta['steps'],meta['rounds'],meta['warmups'])==(BATCH,STEPS,ROUNDS,WARM)
    with np.load(folder/'classes.npz',allow_pickle=False) as a:
        labels=a['truth']
        classes=a['predicted']
    assert labels.shape==classes.shape==(10000,) and classes.max()<=9 and labels.max()<=9
    assert (labels==classes).sum()==meta['digit_correct']
    rows=read(folder,'trials')
    qr=read(folder,'quality')
    quality={(int(t['seed']),t['panel'],t['method']):t for t in qr}
    assert len(quality)==len(qr)==40
    pairs=[(hit,m) for hit in (0,1) for m in METHODS]
    assert len(rows)==len(SEEDS)*len(PANELS)*(ROUNDS+WARM)*len(pairs)
    it=iter(rows)
    summary=[]
    contrasts=[]
    bootstrap=np.random.default_rng(975133)
    for seed in SEEDS:
        rng=random.Random(seed)
        for panel in rng.sample(PANELS,len(PANELS)):
            ix,target=stream(seed,panel,labels)
            fields=np.zeros(target.shape,dtype=np.int64)
            for pos in range(7):
                fields=fields*10+classes[ix[...,pos]]
            fields&=(1<<N_BITS)-1
            expected=np.all(target[...,:2]==target[...,2:],axis=-1)
            base=np.all(fields[...,:2]==fields[...,2:],axis=-1)
            digests={}
            for method in METHODS:
                folded=method.startswith('fold_')
                r=room(N_BITS) if folded else 0
                head=sparse(fields,N_BITS,r)
                ideal=sparse(target,N_BITS,r)
                # Independent closed form for this specific fold position.
                i,j,k,l=fields.transpose(2,0,1)
                alias=((i^k)==1<<20)&(j==l)&(j>=2**21-2)
                assert np.array_equal(head,base|(folded&alias))
                if panel=='collision':
                    assert not expected.any()
                    assert (ideal==int(folded)).all()
                expected_quality=dict(queries=expected.size,unique_images=len(np.unique(ix)),
                    digit_requests=ix.size,source_positives=int(expected.sum()),
                    correct=int((expected==head).sum()),false_positive=int(((~expected)&(head==1)).sum()),
                    false_negative=int((expected&(head==0)).sum()),changed_from_exact=int((head!=base).sum()),
                    ideal_changed=int((ideal!=expected).sum()),wrong_digits=int((labels[ix]!=classes[ix]).sum()))
                q=quality[seed,panel,method]
                assert all(int(q[k])==v for k,v in expected_quality.items())
                packed=np.concatenate((fields,head[...,None]),axis=-1).astype('<i4')
                digests[method]=hashlib.sha256(packed.tobytes()).hexdigest()
            times={a:[] for a in pairs}
            for trial in range(-WARM,ROUNDS):
                for position,(hit,m) in enumerate(rng.sample(pairs,len(pairs))):
                    row=next(it)
                    assert (int(row['seed']),row['panel'],int(row['trial']),int(row['position']),
                            int(row['cached']),row['method'])==(seed,panel,trial,position,hit,m)
                    assert row['output_sha256']==digests[m]
                    wall,device=float(row['wall_ms']),float(row['device_ms'])
                    assert 0<wall<math.inf and 0<device<math.inf
                    if trial>=0:times[hit,m].append((wall,device))
            idx=bootstrap.integers(ROUNDS,size=(4000,ROUNDS))
            for metric,key in enumerate(['wall','device']):
                series={a:np.asarray(data)[:,metric] for a,data in times.items()}
                for (hit,m),a in series.items():
                    ms,lo,hi=stats(a,idx)
                    summary.append(dict(seed=seed,panel=panel,clock=key,cached=hit,method=m,
                                        ms=ms,lo=lo,hi=hi,queries_per_second=STEPS*BATCH*1000/ms))
                tests=[]
                for hit in (0,1):
                    for x,y in [('banks','direct'),('fold_banks','fold_direct'),('fold_banks','banks')]:
                        tests.append(('cached' if hit else 'online',x+'/'+y,series[hit,x],series[hit,y]))
                for m in METHODS:
                    tests.append((m,'online/cached',series[0,m],series[1,m]))
                for context,contrast,u,v in tests:
                    ratio,lo,hi=stats(u/v,idx)
                    contrasts.append(dict(seed=seed,panel=panel,clock=key,context=context,contrast=contrast,
                        ratio=ratio,lo=lo,hi=hi,delta_ms=float(np.median(u-v))))
    cache=read(folder,'cache')
    assert [int(x['trial']) for x in cache]==list(range(-WARM,ROUNDS))
    setup=float(np.median([float(x['ms']) for x in cache[WARM:]]))
    assert len(read(folder,'capture'))==len(pairs)
    out=dict(physical_streams=len(rows),timed_streams=len(rows)*ROUNDS//(WARM+ROUNDS),
             timed_queries=len(rows)*ROUNDS//(WARM+ROUNDS)*BATCH*STEPS,
             queries_before_timing_repeats=BATCH*STEPS*len(PANELS)*len(SEEDS),
             setup_ms=setup,paired_estimates=len(contrasts),checks_passed=True)
    return out,summary,contrasts

def write(folder):
    out,summary,contrasts=score(folder)
    save(folder,'summary',summary)
    save(folder,'comparisons',contrasts)
    (folder/'verification.json').write_text(json.dumps(out,indent=2),encoding='utf8')
    print(out)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',nargs='?',type=Path,default=ROOT/'results/device')
    write(p.parse_args().folder)
