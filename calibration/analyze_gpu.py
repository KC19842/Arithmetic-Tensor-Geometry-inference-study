"""Verify raw paired schedules and calculate primary and diagnostic estimates."""
import csv,json,random,hashlib,statistics as st,math,argparse
from pathlib import Path
from bounds import proposals,widths
HERE=Path(__file__).resolve().parent

def read(folder,name):
    with (folder/name).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))

def write(folder,name,rows):
    with (folder/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def stats(a,indices):
    samples=sorted(st.median(a[i] for i in ii) for ii in indices)
    return st.median(a),samples[99],samples[3899]

def verify(folder):
    if not __debug__: raise ValueError('Assertions must be enabled')
    raw=read(folder,'trials.csv')
    tiles=read(folder,'tiles.csv')
    checks=read(folder,'checks.csv')
    state=json.loads((folder/'run.json').read_text(encoding='utf8'))
    assert state['protocol_sha256']==hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest()
    assert len(raw)==2*2*3*2*24*4 and len(checks)==48
    assert sum(int(t['checked']) for t in checks)==4*(256+2*11)
    def tag(r):
        return int(r['seed']),int(r['n']),r['panel'],int(r['hot']),int(r['trial']),r['arm']
    runs={tag(r):r for r in raw}
    assert len(runs)==len(raw)
    groups={}
    for t in tiles:
        k=int(t['k'])
        g=groups.setdefault(tag(t),{})
        assert k not in g and float(t['event_ms'])>0 and int(t['slot'])==len(g)
        g[k]=float(t['event_ms'])
    count=0
    for seed in state['seeds']:
        rng=random.Random(seed)
        ns=[19,21]
        rng.shuffle(ns)
        for n in ns:
            order=[j*(1<<n)//4 for j in range(2,13)]
            for p in rng.sample(['tight','loose','shared'],3):
                items=proposals(n,p)
                masks={a:widths(items,a) for a in 'RFS'}
                masks['C']=masks['S']
                for rep in range(-3,21):
                    rng.shuffle(order)
                    for hit in rng.sample([False,True],2):
                        for i,a in enumerate(rng.sample(list('RFSC'),4)):
                            key=seed,n,p,int(hit),rep,a
                            v=runs[key]
                            g=groups.get(key,{})
                            assert int(v['position'])==i
                            assert list(g)==([] if hit else [k for k in order if k in masks[a]])
                            assert int(v['profiles'])==len(masks[a]) and len(g)==int(v['launched'])
                            assert int(v['proposals'])==len(items)
                            assert int(v['sum_k'])==sum(g) and int(v['macs'])==256*sum(g)
                            assert int(v['input_bytes'])==40*sum(g)
                            assert math.isclose(float(v['event_ms']),sum(g.values()))
                            assert 0<=float(v['screen_ms'])<=float(v['elapsed_ms'])<float('inf')
                            count+=len(g)
    assert count==len(tiles)
    summary,ratios=[],[]
    rng=random.Random(85173)
    for seed in state['seeds']:
        for n in (19,21):
            for p in ['tight','loose','shared']:
                for hit in (0,1):
                    idx=[rng.choices(range(21),k=21) for _ in range(4000)]
                    tags=dict(seed=seed,n=n,panel=p,hot=hit)
                    series={}
                    for a in 'RFSC':
                        data=[runs[seed,n,p,hit,i,a] for i in range(21)]
                        times=[float(v['elapsed_ms']) for v in data]
                        series[a]=times
                        med,lo,hi=stats(times,idx)
                        summary.append(dict(**tags,arm=a,ms=med,lo=lo,hi=hi,
                            selector_ms=st.median(float(v['screen_ms']) for v in data),
                            device_ms=st.median(float(v['event_ms']) for v in data),
                            **{f:data[0][f] for f in ['profiles','launched','macs','input_bytes']}))
                    for x,y in [('F','S'),('R','S'),('C','S'),('R','F')]:
                        a,b=series[x],series[y]
                        ratio,lo,hi=stats([u/v for u,v in zip(a,b)],idx)
                        ms,dlo,dhi=stats([u-v for u,v in zip(a,b)],idx)
                        ratios.append(dict(**tags,contrast=x+'/'+y,ratio=ratio,lo=lo,hi=hi,
                                            saved_ms=ms,saved_lo=dlo,saved_hi=dhi))
    write(folder,'summary.csv',summary)
    write(folder,'comparisons.csv',ratios)
    output=dict(passed=True,timed_blocks=len([v for v in raw if int(v['trial'])>=0]),
                warmup_blocks=len([v for v in raw if int(v['trial'])<0]),
                tiles_including_warmups=len(tiles),probe_entries=sum(int(t['checked']) for t in checks),
                nontrivial_wraps=sum(int(t['wrapped']) for t in checks))
    (folder/'verification.json').write_text(json.dumps(output,indent=2),encoding='utf8')
    print(output)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',nargs='?',type=Path,default=HERE/'results/gpu')
    verify(parser.parse_args().folder)
