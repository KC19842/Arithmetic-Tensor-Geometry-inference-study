"""Conventional enumeration of explicit two-symbol completions and type counts."""
from decimal import Decimal as D, localcontext
from functools import lru_cache
from geometry import reference, evaluate, save, UNIT


@lru_cache(None)
def maximize(w,m):
    # For a fixed split, count 14 individual letters and one special block.
    # Maximize the type exponent by bisection on its decreasing derivative.
    a,b = D(1)/16, D(1)/4
    ln2, ln14 = D(2).ln(), D(14).ln()
    for _ in range(110):
        p = (a+b)/2
        slope = w*(((1-p)/p).ln()-ln14)+m*ln2
        if slope > 0:
            a = p
        else:
            b = p
    p = (a+b)/2
    v = w*(-p*p.ln()-(1-p)*(1-p).ln()+(1-p)*ln14)/ln2+p*m
    return p, v


def compare(out,ids):
    data = []
    with localcontext() as ctx:
        ctx.prec = 75
        for key,num in ids.items():
            (_,_,_,w,m),count = reference(key)
            p,v = maximize(w,m)
            lo,hi = evaluate(key)[1]
            assert D(lo)/UNIT-D("1e-56") <= v <= D(hi)/UNIT+D("1e-56")
            data.append(dict(id=num, partitions=count, proportion=format(p,".25f"), price=format(v,".25f")))
    save(out/"blocks.csv",data)
    return dict(types=len(data), partitions=sum(r["partitions"] for r in data), mismatches=0)
