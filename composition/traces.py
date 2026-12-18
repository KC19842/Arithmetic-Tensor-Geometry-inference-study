"""Test source-cut rank feasibility on the exact V9 candidate traces."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import sys
from exponents import ROOT,D,Q_BITS,save,scale
from lower import ATG, count_limit
sys.path.insert(1,str(ROOT/"global_error"))
import certify
from geometry import UNIT, evaluate, rounded, LN2, exponent, lg, terminal_heights
from decisions import blend, blend_intervals, order, update
from all_budgets import certified, ranking


def gain(t):
    g,j=evaluate(t)[:2]
    return g[0]-j[1],g[1]-j[0]


def shape(t):
    d,n,mask=t
    y=terminal_heights(n,mask)
    return d,tuple(sorted((abs(y[0]),abs(y[-1])))),y[-1]-y[0]


def best(counts,ids):
    top=max(counts,key=lambda t:(gain(t)[0],counts[t],-ids[t]))
    assert top[0]!=4 and counts[top]>=10
    for t in counts:
        if gain(t)[1]>=gain(top)[0]:
            assert shape(top)==shape(t) and evaluate(t)==evaluate(top)
    return top


@lru_cache(None)
def grouped(t,m):
    o,j,_,w,v=evaluate(t)
    n=D**m
    lost=n-15**m
    assert 2*lost<=n
    a=(F(v[0],w[1])*LN2[0]*UNIT).__floor__()
    b=(F(v[1],w[0])*LN2[1]*UNIT).__ceil__()
    lo=lg(n-2*lost+lost*F(exponent(a,False),UNIT))[0]
    hi=lg(n-2*lost+lost*F(exponent(b,True),UNIT))[1]
    price=(w[0]*lo).__floor__(),(w[1]*hi).__ceil__()
    equal=m==1 or v[1]==0
    if equal:
        assert price[0]<=m*j[1] and price[1]>=m*j[0]
    else:
        assert price[0]>m*j[1]
    return price,equal


def substitute(base,old,new,m):
    return tuple(base[i]-m*old[1-i]+new[i] for i in (0,1))


def saturated(counts,base):
    widths=[]
    for t in counts:
        w,m=evaluate(t)[3:]
        widths.append((w[0]-m[1],w[1]-m[0]))
    return base[0]-max(b for a,b in widths),base[1]-max(a for a,b in widths)


def bounds(out):
    rows=[]
    for j in (1,2,10,11,351,3024,5976,221136):
        # A certified lower bound, avoiding decimal serialization of huge integers.
        b=(ATG[0]*F(16,15)**j-Q_BITS).__ceil__()
        digits,prefix=scale(b)
        rows.append(dict(corrections=j,q=Q_BITS,lower_b=b if digits<=25 else "",
            lower_digits=digits,leading_digits=prefix,excluded_at_26=int(b>26)))
    save(out/"source_cut.csv",rows)
    return rows


def audit(out):
    ids={tuple(int(r[k]) for k in ("offset_16","warps","mask")):int(r["id"])
         for r in certify.read(certify.DATA/"catalog.csv")}
    records,stat,changes=[],{},[]
    low=min(gain(t)[0] for t in ids if t[0]!=4)
    high=max(gain(t)[1] for t in ids if t[0]==4)
    assert low>high and count_limit(Q_BITS)==10
    for case,plans in certify.cases():
        panel=case["panel"]
        tag=panel if panel in ("new","swap") else "archived"
        h=[p["hardware"] for p in plans]
        g=[p["geometry"] for p in plans]
        names=[p["name"] for p in plans]
        keys=[tuple(sorted(p["counts"].items())) for p in plans]
        fields={("saturated",0):[]}
        for p in plans:
            counts=p["counts"]
            c=sum(v for t,v in counts.items() if t[0]!=4)
            assert c>=351 and c>=3024
            base=certify.price(counts)
            assert rounded(base)==p["geometry"]
            t=best(counts,ids)
            orig,joint=evaluate(t)[:2]
            sat=saturated(counts,base)
            fields["saturated",0].append(sat)
            for m in range(1,11):
                price,equal=grouped(t,m)
                goal=substitute(base,orig,tuple(x*m for x in joint),m)
                actual=substitute(base,orig,price,m)
                fields.setdefault(("independent",m),[]).append(goal)
                fields.setdefault(("grouped",m),[]).append(actual)
            records.append(dict(panel=panel,case=case["case"],plan=p["name"],
                  crossing=c,top=ids[t],multiplicity=counts[t],same_price_at_10=int(equal),
                  base=p["geometry"],local_10=rounded(goal),
                  grouped_10=rounded(actual),saturated=rounded(sat)))
        for (model,m),boxes in fields.items():
            u=[rounded(x) for x in boxes]
            for mode,old,v,check in (
                    ("pure",g,u,certified(boxes,keys)),
                    ("mixed",blend(h,g),blend(h,u),certified(blend_intervals(h,boxes),list(zip(h,keys))))):
                assert check==ranking(v),(case,model,m,mode)
                row=stat.setdefault((tag,model,m,mode),Counter())
                update(row,old,v)
                if ranking(old)!=ranking(v):
                    changes.append(dict(panel=panel,case=case["case"],model=model,m=m,mode=mode,
                        before=" ".join(names[i] for i in order(old)),after=" ".join(names[i] for i in order(v))))
    data=[dict(panel=tag,model=model,m=m,mode=mode,**val)
          for (tag,model,m,mode),val in stat.items()]
    save(out/"orders.csv",data)
    save(out/"traces.csv",records)
    if changes:
        save(out/"changes.csv",changes)
    return dict(plans=len(records), source_min=min(r["crossing"] for r in records),
        top_min=min(r["multiplicity"] for r in records),
        min_cross_gain_units=low,max_internal_gain_units=high,unit_power=92,
        same_price_at_10=sum(r["same_price_at_10"] for r in records),
        changed_orders=len(changes), excluded_cut_rank_at_11=len(records),precision=bounds(out))
