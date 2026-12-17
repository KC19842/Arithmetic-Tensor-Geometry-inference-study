"""Analyze paired timings. No CUDA and no model loading required."""
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent/'results'
RESAMPLES=4000
BOOT_SEED=9412
PAIRS='E/D A/D A/B A/C B/D D-G/D D-R/D M/D D-cache/D Graph/D LRU/D D/P A/Graph A/LRU D-G/E'.split()

def write(path,rows):
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def load(path):
    return json.loads(path.read_text(encoding='utf-8'))

def estimate(x,index):
    draws=np.median(x[index],axis=1)
    return (np.median(x),*np.percentile(draws,[2.5,97.5])),draws

def ratio_samples(times):
    r={}
    for c in PAIRS:
        ref,test=c.split('/')
        r[c]=times[ref]/times[test]
    r['interaction_B']=r['B/D']/r['A/C']
    r['interaction_native']=r['D-G/D']/r['A/C']
    return r

def breakdown(root,run):
    folder=root/run
    tag='' if run=='primary' else '_'+run
    meta=load(folder/'run.json')
    rounds=meta['rounds']
    N=meta['requests']
    rng=np.random.default_rng(BOOT_SEED+meta['seed'])
    plans={(p['model'],p['batch']):p for p in load(folder/'plans.json')}
    info={(p['model'],p['batch'],p['workload'],p['arm']):p
          for p in load(folder/'quality_and_memory.json')}
    cells=defaultdict(lambda:defaultdict(dict))
    with (folder/'trials.csv').open(encoding='utf-8',newline='') as f:
        for t in csv.DictReader(f):
            key=(t['model'],int(t['batch']),t['workload'])
            trial=int(t['trial'])
            arm=t['arm']
            if trial in cells[key][arm] or t['passed']!='True':
                raise ValueError((key,trial,arm))
            cells[key][arm][trial]=float(t['ms'])
    summary,comparisons,scaling,setup=[],[],[],[]
    groups=defaultdict(list)
    for (name,batch),p in sorted(plans.items()):
        for label,s in p['strategies'].items():
            route=p['paths'][s['key']]
            setup.append(dict(run=run,model=name,batch=batch,arm=label,
                      **{k:v for k,v in s.items() if k!='gate'},
                      applicable=(s['gate'] or {}).get('applicable'),
                      path_guard_ms=route['guard_ms'],path_capture_ms=route['capture_ms'],
                      fusion_ms=p['fusion_ms'] if meta['arms'][label]['conventional'] else 0,
                      inclusive_search_ms=p['search_ms'] if label=='B' else 0))
    for (name,batch,work),orders in sorted(cells.items()):
        if set(orders)!=set(meta['arms']): raise ValueError('Missing arm')
        tags=dict(model=name,batch=batch,workload=work)
        strategies=plans[name,batch]['strategies']
        idx=rng.integers(0,rounds,size=(RESAMPLES,rounds))
        times={}
        amortized={}
        for a in meta['arms']:
            x=np.array([orders[a][i] for i in range(rounds)])
            times[a]=x
            (ms,lo,hi),_=estimate(x,idx)
            q=info[name,batch,work,a]
            s=strategies[a]
            amortized[a]=x+s['setup_ms']/N
            summary.append(dict(**q,ms=ms,lo=lo,hi=hi,ips=1000*batch/ms,
                        accuracy=q['correct']/q['count'],amortized_ms=ms+s['setup_ms']/N,
                        **{k:v for k,v in s.items() if k!='gate'}))
            for windows in (1,4,16,64,256):
                count=windows*N
                cold=s['setup_ms']/count
                scaling.append(dict(run=run,**tags,arm=a,batches=count,windows=windows,
                    setup_ms=s['setup_ms'],amortized_ms=ms+cold,lo=lo+cold,hi=hi+cold,
                    amortized_ips=1000*batch/(ms+cold)))
        for c,x in ratio_samples(times).items():
            (ratio,lo,hi),draws=estimate(x,idx)
            adjusted=np.median(ratio_samples(amortized)[c])
            comparisons.append(dict(**tags,contrast=c,ratio=ratio,lo=lo,hi=hi,
                                    amortized_ratio=adjusted))
            for group,desc in [('all','all'),('model',name),('workload',work),
                                ('batch',batch),('model_batch',f'{name}_{batch}')]:
                groups[group,desc,c].append((ratio,draws,adjusted))
    write(root/f'summary{tag}.csv',summary)
    write(root/f'comparisons{tag}.csv',comparisons)
    aggregate=[]
    def geomean(values):
        return np.exp(np.mean(np.log(values),axis=0))
    for (kind,value,c),entries in groups.items():
        points,draws,adjusted=zip(*entries)
        lo,hi=np.percentile(geomean(draws),[2.5,97.5])
        aggregate.append(dict(run=run,group=kind,value=value,contrast=c,cells=len(entries),
                              ratio=geomean(points),lo=lo,hi=hi,amortized_ratio=geomean(adjusted)))
    return aggregate,scaling,setup

def midranks(x):
    _,inverse,counts=np.unique(x,return_inverse=True,return_counts=True)
    return (np.cumsum(counts)-(counts-1)/2)[inverse]

def rho(x,y):
    a,b=midranks(x),midranks(y)
    if np.ptp(a)==0 or np.ptp(b)==0: return None
    return float(np.corrcoef(a,b)[0,1])

def prediction(root):
    scans={r:load(root/r/'order_scan.json') for r in ('primary','repeat')}
    results=[]
    for run,rows in scans.items():
        for size in sorted({r['batch'] for r in rows}):
            def ordered(items):
                return sorted([r for r in items if r['batch']==size],key=lambda a:a['order'])
            cells=ordered(rows)
            target=ordered(scans['repeat'])
            if len(cells)!=24 or [r['order'] for r in cells]!=[r['order'] for r in target]:
                raise ValueError('Order mismatch')
            ms=np.array([r['ms'] for r in cells])
            second=np.array([r['ms'] for r in target])
            scores={s:[r[s] for r in cells] for s in ('line','axes','temporary_elements','macs','flops')}
            scores['logical_bytes']=[r['read_bytes']+r['write_bytes'] for r in cells]
            scores['autotune']=ms
            for name,x in scores.items():
                best=(next(i for i,r in enumerate(cells) if r['selected'])
                      if name=='autotune' else int(np.argmin(x)))
                # Positive association means higher scores tend to take longer.
                results.append(dict(run=run,batch=size,predictor=name,orders=len(ms),
                    rho=rho(x,ms) if name!='autotune' else None,
                    rho_repeat=rho(x,second) if run=='primary' else None,
                    chosen=cells[best]['order'],chosen_ms=ms[best],fastest_ms=min(ms),
                    chosen_over_fastest=ms[best]/min(ms),
                    chosen_over_repeat_fastest=second[best]/min(second) if run=='primary' else None))
    write(root/'prediction.csv',results)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',nargs='?',type=Path,default=ROOT)
    root=parser.parse_args().root
    blocks=[breakdown(root,run) for run in ('primary','repeat')]
    for name,sets in zip(('aggregate','scaling','setup'),zip(*blocks)):
        rows=sets[0]+sets[1]
        write(root/(name+'.csv'),rows)
        print(name,len(rows))
    prediction(root)

if __name__=='__main__':
    main()
