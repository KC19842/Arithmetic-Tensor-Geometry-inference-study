"""Rebuild each support witness and independently check aggregate CUDA data."""
import csv, json
from fractions import Fraction
from collections import Counter
from pathlib import Path
from bounds import Proposal,proposals,square,reject
from certificates import witness
ROOT=Path(__file__).resolve().parent/'results'

def read(file):
    with (ROOT/file).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))

def main():
    if not __debug__:raise ValueError('Use Python without -O')
    rows=read('screen.csv')
    assert len(rows)==2448+28512
    table=[]
    for line,r in enumerate(rows,2):
        if r['square']=='0':continue
        p=Proposal(*(int(r[k]) for k in ('n','m','v','b','q')),Fraction(r['epsilon']))
        assert p.support==int(r['S'])
        proof=witness(p)
        if proof is None:raise AssertionError(('unverified',line,p))
        table.append(dict(csv_line=line,**proof))
    pilot=0
    for n in (19,21):
        for p in proposals(n,'shared'):
            if reject(p,'F') or not square(p):continue
            assert witness(p)
            pilot+=1
    assert pilot==19
    for folder in ('fast','verified'):
        assert (ROOT/folder/'checks.csv').read_bytes()==(ROOT/'gpu/checks.csv').read_bytes()
        assert (ROOT/folder/'trials.csv').exists()
    summary=dict(rows=len(rows),passed=len(table),added=sum(int(r['added']) for r in rows),
                 depths=dict(Counter(x['depth'] for x in table)),
                 gpu_extra_candidates=pilot,identical_gpu_probe_hashes=True)
    with (ROOT/'certificates.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=table[0].keys())
        w.writeheader()
        w.writerows(table)
    (ROOT/'certificates.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    print(summary)

if __name__=='__main__':
    main()
