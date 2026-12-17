"""Verify the family bound, exact dense scores, and the transfer of earlier screens."""
import hashlib, csv, json, itertools
from pathlib import Path
from fractions import Fraction
from collections import Counter
import numpy as np
from bounds import Proposal, proposals, conventional, feng
from certificates import witness
from model import min_width,room,dense,sparse,direct,stress_fields

HERE=Path(__file__).resolve().parent


def check_partitions():
    # All 15 set partitions of the four high pairs into channels per bank.
    labels=[(0,)]
    for _ in range(3):
        labels=[s+(t,) for s in labels for t in range(max(s)+2)]
    i,j,k,l=np.indices((4,)*4).reshape(4,-1)
    I,J,K,L=i//2,j//2,k//2,l//2
    exact=(i==k)&(j==l)
    cases=0
    for x,y in itertools.product(labels,repeat=2):
        u,v=np.array(x),np.array(y)
        aa=u[2*I+J]==u[2*K+L]
        bb=v[2*I+L]==v[2*K+J]
        z=((j&1)-(i&1))*((l&1)-(k&1))*aa + ((i%2==l%2)&(j%2==k%2)&bb)
        loss=int(np.sum((((-127*z+64)%128-64)-exact)**2))
        union=int(((aa|bb)&((I!=K)|(J!=L))).sum())//16
        assert loss==4*union and loss>=8*(4-min(len(set(x)),len(set(y))))
        cases+=1
    assert cases==225
    return cases


def run():
    if not __debug__:raise ValueError('Use Python without -O')
    summary={'partitions':check_partitions(),'dense':[], 'boundary':[], 'panels':[]}
    for n in [2,3,4]:
        d=1<<n
        fields=np.indices((d,)*4).transpose(1,2,3,4,0)
        target=direct(fields,n)
        for r in range(d*d//8+1):
            table,cancel=dense(n,r)
            assert np.array_equal(sparse(fields,n,r),table)
            assert np.array_equal(direct(fields,n,r),table)
            assert np.sum((table-target)**2)==8*r and cancel>0
            summary['dense'].append(dict(n=n,r=r,entries=d**4,squared_error=8*r,cancellations=cancel))
    records=[]
    for n in (19,21):
        for panel,denom in [('tight',1024),('loose',128)]:
            eps=Fraction(1,denom)
            slots=(1<<(n-1))**2
            w=min_width(n,eps)
            r=room(n,eps)
            fields=stress_fields(n,r)
            for folds in (0,r-1,r,r+1):
                assert np.array_equal(sparse(fields,n,folds),direct(fields,n,folds))
                assert (8*folds<=(eps*(1<<n))**2)==(folds<=r)
            summary['boundary'].append(dict(n=n,panel=panel,N=slots,r=r,minimum=w,
                min_total=2*w,allowed_squared_error=8*r,one_more=8*(r+1)))
            for group,items in [('previous',proposals(n,panel)),('frontier',[
                    Proposal(n,m,v,1,7,eps) for m in (w-1,w,w+1,slots)
                    for v in (w-1,w,w+1,slots)])]:
                result=Counter()
                for p in items:
                    rank=bool(conventional(p))
                    old=feng(p)
                    new=witness(p) is not None
                    family=min(p.m,p.v)<w
                    assert not (rank or old or new) or family
                    flags=dict(rank=rank,prior=rank or old,support=new,
                               combined=rank or old or new,extra_over_prior=new and not(rank or old),
                               family=family,extra_over_family=(old or new) and not family)
                    result.update(flags)
                    records.append(dict(n=n,panel=panel,group=group,m=p.m,v=p.v,
                                        **{k:int(v) for k,v in flags.items()}))
                summary['panels'].append(dict(n=n,panel=panel,group=group,total=len(items),**result))
    return summary,records


def write(out):
    out.mkdir(exist_ok=True)
    summary,records=run()
    with (out/'decisions.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    (out/'checks.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    print('Exhaustive dense entries',sum(x['entries'] for x in summary['dense']))
    for row in summary['panels']:print(row)


if __name__=='__main__':
    write(HERE/'results')
