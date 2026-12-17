"""Check the screening inequalities and export the exploratory panel."""
import csv,hashlib,json,itertools,math
from collections import Counter
from decimal import Decimal as D,localcontext
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
from bounds import Proposal,conventional,feng,margin,square,GUARD,proposals

ROOT=Path(__file__).resolve().parent/'results'

@lru_cache(None)
def wire_value(n,w):
    # Independent decimal calculation using actual distances and hub location.
    with localcontext() as ctx:
        ctx.prec=80
        c=1/D(2).sqrt()
        ln2=D(2).ln()
        z=D(w).ln()/(2*ln2)
        h=c*(1-z/(n*n-z*z).sqrt()) if z<c*n else D(0)
        cost=4*n*(c*c+(c-h)**2).sqrt()+2*h*D(w).ln()/ln2
        return (((cost-4*n)/(4*c))*ln2).exp()

@lru_cache(None)
def unit(n):
    with localcontext() as ctx:
        ctx.prec=80
        return (-D(2).sqrt()*n*D(2).ln()).exp()

def check(p):
    s=math.floor((p.eps*(1<<p.n)*(1<<p.b))**2)
    assert p.support==s
    with localcontext() as ctx:
        ctx.prec=76
        m=wire_value(p.n,p.m)
        v=wire_value(p.n,p.v)
        loss=s*unit(p.n)
        decimal=1-m-v-loss
        coarse=1-2*max(m,v)-loss
    assert math.isclose(float(decimal),margin(p),abs_tol=1e-12,rel_tol=1e-12)
    assert square(p)==(decimal>D('1e-10'))
    r=conventional(p)
    f=feng(p)
    # Negative alternative. First use the grid to find an error-free
    # subtable, then apply a whole-alphabet square witness if possible.
    d=1<<p.n
    clean=d-(s+1)//2
    if clean>=2:
        nr=math.log2(clean)
        def cost(w):
            z=min(math.log2(w)/2,nr/math.sqrt(2))
            return math.exp2(z+math.sqrt(nr*nr-z*z)-nr*math.sqrt(2))
        clean_decision=cost(p.m)+cost(p.v)<1-GUARD
    else:
        clean_decision=False
    return dict(n=p.n,m=p.m,v=p.v,b=p.b,q=p.q,epsilon=str(p.eps),S=s,
        rank=int(r=='rank'),boundary=int(r=='boundary'),feng=int(f),coarse=int(coarse>D('1e-10')),
        clean=int(clean_decision),margin=margin(p),square=int(square(p)),
        prior=int(bool(r or f)),added=int(not r and not f and square(p)),
        beyond_clean=int(not r and not f and not clean_decision and square(p)))

def examples():
    # Build explicit A and B via rank-one terms assigned to either channel bank.
    seen=0
    for d in (2,4,8):
        for b,q in ((0,3),(1,7),(4,4)):
            for drop in (0,1,d):
                pairs=list(itertools.product(range(d),repeat=2))[:d*d-drop]
                m=len(pairs)//2
                v=len(pairs)-m
                a=set(pairs[:m])
                h=set(pairs[m:])
                support=err2=0
                for i,j,k,l in itertools.product(range(d),repeat=4):
                    # Membership of a pair selects a single product indicator.
                    first=(i,j) in a and (k,l)==(i,j)
                    second=(i,l) in h and (k,j)==(i,l)
                    x=(int(first)+int(second))*((1<<q)+1)
                    delta=int(i==k and j==l)-x%(1<<q)
                    support+=int(delta!=0)
                    err2+=delta*delta
                assert err2==support==drop
                eps=Fraction(math.ceil(math.sqrt(err2)*1024),d*1024)
                if eps<1:
                    p=Proposal(d.bit_length()-1,m,v,b,q,eps)
                    assert not (conventional(p) or feng(p) or square(p))
                    seen+=1
    # d=2 balanced exact counterexample to a naive unequal-boundary extension.
    e=((0,1),(-1,0))
    for i,j,k,l in itertools.product(range(2),repeat=4):
        assert (i==k)*(j==l)==(i==j)*(k==l)-e[i][l]*e[j][k]
    p=Proposal(3,5,3,0,7,Fraction(1,8))
    assert conventional(p)=='boundary'
    for d in range(2,65):
        assert min(h+(d-h)*(d-h-1)//2 for h in range(d+1))==d-1
    return seen

def base_cases():
    with (ROOT/'original.csv').open(encoding='utf8',newline='') as fp:
        for r in csv.DictReader(fp):
            p=Proposal(*(int(r[k]) for k in ('bits','m','v','b','q')),Fraction(r['epsilon']))
            item=check(p)
            assert item['rank']==int(r['baseline'])
            assert item['prior']==int(r['joint'])
            assert not (item['square'] and r['widths'] in ('full','split'))
            yield dict(panel=r['panel'],**item)

def test_cases():
    # Exhaust the specified grid without selecting on outcomes.
    for n,total,split,b,q,e in itertools.product(range(16,25),range(2,13),(2,3,4),
            (0,1,2,4),(3,7,16,31),(128,256,512,1024,2048,4096)):
        k=total*(1<<n)//4
        m=split*k//8
        p=Proposal(n,m,k-m,b,q,Fraction(1,e))
        yield dict(panel='extension',**check(p))

def summary(rows):
    return dict(total=len(rows),**{k:sum(r[k] for r in rows) for k in
            ('rank','boundary','feng','prior','square','added','beyond_clean')},
            added_over_coarse=sum(r['added'] and not r['coarse'] for r in rows))

def save(name,rows):
    with (ROOT/name).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def run():
    if not __debug__:raise ValueError('Use Python without -O')
    passed=examples()
    old=list(base_cases())
    assert len(old)==2448
    extra=list(test_cases())
    assert len(extra)==28512
    rows=old+extra
    save('screen.csv',rows)
    out={k:summary([r for r in rows if r['panel']==k]) for k in ('reference','reserved','extension')}
    out['per_epsilon']={e:summary([r for r in extra if r['epsilon']==e])
                        for e in sorted({r['epsilon'] for r in extra})}
    ablations=[]
    for n,panel in itertools.product((19,21),('tight','loose','shared')):
        selected=[check(p) for p in proposals(n,panel)]
        masks={name:{r['m']+r['v'] for r in selected if not any(r[t] for t in tests)}
               for name,tests in [('R',['rank','boundary']),('F',['prior']),('S',['prior','square']),
                                   ('clean',['prior','clean']),('coarse',['prior','coarse'])]}
        ablations.append(dict(n=n,panel=panel,**summary(selected),
                              **{'widths_'+name:len(mask) for name,mask in masks.items()}))
    save('gpu_ablations.csv',ablations)
    out['explicit_controls']=passed
    out['original_sha256']=hashlib.sha256((ROOT/'original.csv').read_bytes()).hexdigest()
    (ROOT/'math.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    print(out)

if __name__=='__main__':
    run()
