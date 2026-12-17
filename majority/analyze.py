"""Check trial plans and compute paired bootstrap intervals. CPU only."""
import argparse,csv,json,hashlib,random
from pathlib import Path
import numpy as np
from cases import probes,arms,target,SIZES,MOD_BITS,PANELS,SEEDS,METHODS,WARM,ROUNDS,BATCH
from audit import write
from factors import build

HERE=Path(__file__).resolve().parent

def read(file):
    with file.open(encoding='utf8',newline='') as src:return list(csv.DictReader(src))

def sha(data):
    return hashlib.sha256(data).hexdigest()

def interval(data,index):
    boot=np.sort(np.median(data[index],axis=1))
    return [float(np.median(data)),float(boot[99]),float(boot[3899])]

def check_setup(source,regenerate):
    records=read(source/'setup.csv')
    by={(int(r['n']),int(r['q']),r['method']):r for r in records}
    assert len(records)==len(by)==32
    width={(int(r['n']),int(r['q'])):r for r in read(HERE/'results/fixed.csv')}
    for n in SIZES:
        for q in MOD_BITS:
            for m in METHODS:
                w=int(width[n,q]['fixed_minimum' if m=='reduced' else m])
                if regenerate:
                    data=[f for b in (0,1) for f in build(n,q,m,b)]
                for packed in ([0,1] if q==1 else [0]):
                    name=m+('_packed' if packed else '_byte')
                    r=by[n,q,name]
                    align=32 if packed else 4
                    pad=(w+align-1)//align*align
                    assert (w,pad,pad*4**n*4//(8 if packed else 1))==tuple(
                        int(r[k]) for k in ('width','physical_width','factor_bytes'))
                    assert min(float(r[k]) for k in ('build_ms','pack_upload_ms'))>0
                    if regenerate:
                        hashes=[]
                        for a in data:
                            z=np.zeros((4**n,pad),dtype=np.int8)
                            z[:,:w]=a
                            if packed:z=np.packbits(z&1,axis=1,bitorder='little')
                            hashes.append(sha(z))
                        assert ' '.join(hashes)==r['hashes']
                        del z
                if regenerate:del data

def analyze(folder,output,regenerate=False):
    if not __debug__:raise ValueError('Assertions required')
    state=json.loads((folder/'run.json').read_text())
    assert all(sha((HERE/f).read_bytes())==h for f,h in state['source'].items())
    assert (state['queries'],state['seeds'],state['rounds'],state['warmups'])==(BATCH,list(SEEDS),ROUNDS,WARM)
    check_setup(folder,regenerate)
    rng=random.Random(388253)
    boot=np.random.default_rng(95123)
    trials=read(folder/'trials.csv')
    it=iter(trials)
    summary=[];comparisons=[]
    for n,q in rng.sample([(n,q) for n in SIZES for q in MOD_BITS],len(SIZES)*len(MOD_BITS)):
        methods=arms(q)
        for seed in SEEDS:
            for panel in rng.sample(PANELS,len(PANELS)):
                fields=probes(n,seed,panel)
                expected=sha(target(fields).astype('<i4'))
                measurements={m:[] for m in methods}
                for rep in range(-WARM,ROUNDS):
                    for pos,m in enumerate(rng.sample(methods,len(methods))):
                        r=next(it)
                        assert [int(r[k]) for k in ('n','q','seed','trial','position')]==[n,q,seed,rep,pos]
                        assert (r['panel'],r['method'],r['sha256'])==(panel,m,expected)
                        a,b=float(r['wall_ms']),float(r['device_ms'])
                        assert 0<a<float('inf') and 0<b<float('inf')
                        if rep>=0:measurements[m].append((a,b))
                idx=boot.integers(ROUNDS,size=(4000,ROUNDS))
                for i,clock in enumerate(['wall','event']):
                    series={m:np.array(data)[:,i] for m,data in measurements.items()}
                    tags=dict(n=n,q=q,seed=seed,panel=panel,clock=clock)
                    for m,a in series.items():
                        ms,lo,hi=interval(a,idx)
                        summary.append(dict(**tags,method=m,ms=ms,lo=lo,hi=hi,queries_s=1000*BATCH/ms))
                    tests=[('majority_formula','direct'),('blocked_sparse','direct')]
                    for b in (('byte','packed') if q==1 else ('byte',)):
                        for x,y in [('blocked','ordinary'),('ordinary','cover'),('ordinary','reduced'),
                                    ('cover','reduced'),('blocked','reduced'),('reduced','direct'),
                                    ('reduced','majority_formula')]:
                            tests.append((x+'_'+b,y+'_'+b if y in METHODS else y))
                    if q==1:tests.extend([(m+'_byte',m+'_packed') for m in METHODS])
                    for x,y in tests:
                        a,b=series[x],series[y]
                        ratio,lo,hi=interval(a/b,idx)
                        comparisons.append(dict(**tags,contrast=x+'/'+y,ratio=ratio,lo=lo,hi=hi,
                                                difference_ms=float(np.median(a-b))))
    assert next(it,None) is None and len(trials)==4800
    write(output/'summary.csv',summary)
    write(output/'comparisons.csv',comparisons)
    print('Verified raw launches, summary rows, paired intervals:',len(trials),len(summary),len(comparisons))

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('folder',type=Path,nargs='?',default=HERE/'results/timing')
    folder=arg.parse_args().folder
    analyze(folder,folder)
