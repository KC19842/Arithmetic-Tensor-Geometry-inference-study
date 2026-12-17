"""Cross-check supplemental observations and summary tables against raw records."""
import csv,json,math,statistics as stat
from collections import defaultdict
from pathlib import Path
from xml.etree import ElementTree
from hashlib import sha256

HERE=Path(__file__).resolve().parent
R=HERE/'results'
def read(name):
    with (R/(name+'.csv')).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

def check(run,summary,comparisons,extra=False):
    def case(r):
        return (r['seed' if extra else 'model'],r['batch'],r['workload'])
    cells=defaultdict(dict)
    blocks=defaultdict(set)
    samples=read(run+'/trials')
    for r in samples:
        a=r['arm']
        key=case(r)+(a,)
        trial=int(r['trial'])
        assert trial not in cells[key]
        cells[key][trial]=float(r['ms'])
        blocks[case(r)+(trial,)].add(int(r['position']))
        assert r['passed']=='True' and not int(r['changed'])
        assert float(r['relative_l2'])<=1e-4 and float(r['kl_nats'])<=1e-6
        assert float(r['ms'])>0 and math.isfinite(float(r['ms']))
        if extra:
            hits=15 if r['workload']=='sliding' and a in ('Hidden','Logits') else 0
            count=32 if a in ('Hidden','Logits','Split','Halves') else 16
            assert int(r['hits'])==hits and int(r['misses'])==count-hits
    assert all(p==set(range(16 if extra else 12)) for p in blocks.values())
    assert all(set(t)==set(range(15)) for t in cells.values())
    rows=read(summary)
    assert len(rows)==len(cells)==(128 if extra else 540)
    traces=defaultdict(set)
    for r in rows:
        c=case(r)
        traces[c].add(r['trace'])
        x=stat.median(cells[c+(r['arm'],)].values())
        assert x==float(r['ms']) and float(r['lo'])<=x<=float(r['hi'])
        assert math.isclose(float(r['ips']),1000*int(r['batch'])/x)
        assert r['passed']=='True' and r['hardware_dram_bytes']==''
    assert all(len(v)==1 for v in traces.values())
    pairs=read(comparisons)
    assert len(pairs)==(72 if extra else 765)
    for r in pairs:
        c=case(r)
        def ratio(q,i):
            a,b=q.split('/')
            return cells[c+(a,)][i]/cells[c+(b,)][i]
        def score(i):
            name=r['contrast']
            if name=='interaction_B': return ratio('B/D',i)/ratio('A/C',i)
            if name=='interaction_native': return ratio('D-G/D',i)/ratio('A/C',i)
            return ratio(name,i)
        value=stat.median(score(i) for i in range(15))
        assert math.isclose(float(r['ratio']),value)
        assert float(r['lo'])<=value<=float(r['hi'])
    return dict(timed_streams=len(samples),summary_rows=len(rows),contrasts=len(pairs),
                changed=0,max_relative_l2=max(float(r['relative_l2']) for r in samples))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python without -O.')
    report={r:check(r,'summary'+suffix,'comparisons'+suffix) for r,suffix in
            [('primary',''),('repeat','_repeat')]}
    report['reuse']=check('reuse','reuse/summary','reuse/comparisons',True)
    assert json.loads((R/'reuse/run.json').read_text())['sha256']==sha256((HERE/'modes.npz').read_bytes()).hexdigest()
    assert len(read('arithmetic_ablation'))==1344 and len(read('scaling'))==5400
    assert len(read('prediction'))==42 and len(read('aggregate'))==714
    assert len(read('setup'))==216 and (R/'dashboard.html').stat().st_size>10000
    for name in ['attribution','amortization']:
        assert ElementTree.parse(R/(name+'.svg')).getroot().tag.endswith('svg')
    print(report)
    (R/'table_checks.json').write_text(json.dumps(report,indent=2),encoding='utf8')
