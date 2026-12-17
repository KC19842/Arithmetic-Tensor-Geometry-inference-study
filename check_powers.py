"""Post-review sensitivity using Feng §14.4, Eq. (14.7).
Only for the same integral target and zero-excess rectangle as in the study.
No neural requests or GPU timings enter here. Standard library only.
"""
from decimal import Decimal as D, localcontext
from pathlib import Path
import csv, json

ROOT=Path(__file__).resolve().parent/'results'

def margins(n,m,v,b,q,tol):
    """Evaluate k=1,2,3,4 unless the adjusted gap is already nonpositive."""
    with localcontext() as ctx:
        ctx.prec=90
        log2=D(2).ln()
        a,z=(D(x).ln()/(2*n*log2) for x in (m,v))
        gap=D(0)
        if a*a+z*z<1:
            u,w=(1-a*a).sqrt(),(1-z*z).sqrt()
            c=((1+a*w+u*z)/2).sqrt()
            delta=2*(1+u*w+a*z).sqrt()
            gap=max(D(0),4*n*(1-c)/delta-1)
        if tol==0:
            b=0
        for k in range(1,5):
            net=gap-D(k).ln()/log2
            if net<=0:
                return
            t=D(q)/(k*b+q)
            alpha=(1+3*tol**k).ln()/log2
            if alpha<t:
                h=-sum(x*x.ln()/log2 for x in (t-alpha,alpha,1-t) if x)
                yield k,(t-alpha)*net-h

def panel():
    with (ROOT/'arithmetic_ablation.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            if r['mode']=='wrapped' and r['arm']=='joint':
                yield 'original',r,'tolerance','excluded'
    with (ROOT/'screening'/'decisions.csv').open(encoding='utf8') as f:
        for r in csv.DictReader(f):
            yield r['panel'],r,'epsilon','atg'

def verify():
    results={}
    for name,row,err,flag in panel():
        n,m,v,b,q=(int(row[x]) for x in ('bits','m','v','b','q'))
        values=dict(margins(n,m,v,b,q,D(row[err])))
        good=[k for k,x in values.items() if x>D('1e-10')]
        if int(1 in good)!=int(row[flag]):
            raise AssertionError(('One-copy mismatch',name,row))
        if row.get('widths') in ('split','full') and good:
            raise AssertionError('Feasible control rejected')
        info=results.setdefault(name,dict(settings=0,one_copy=0,any_k=0,additional=[]))
        info['settings']+=1
        info['one_copy']+=int(1 in good)
        info['any_k']+=int(bool(good))
        if name!='original':
            info.setdefault('additional_beyond_rank_and_one_copy',0)
            info['additional_beyond_rank_and_one_copy']+=int(bool(good) and 1 not in good and not int(row['baseline']))
        if good and 1 not in good:
            info['additional'].append(dict(n=n,m=m,v=v,b=b,q=q,tolerance=row[err],
                                        rank_excluded=row.get('baseline'),
                                        k=good[0],margin=str(values[good[0]])))
    return results

if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
