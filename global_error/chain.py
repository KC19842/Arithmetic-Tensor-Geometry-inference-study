"""Two equal-alphabet labels with common site B on a line.

W is the span. L=0 denotes a central B. Otherwise L is the shorter of
AB and BC with B at an endpoint, including L=W when the leaves coincide.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from certify import save, UNIT
from geometry import lg, LN2, exponent, scaled, decimal_pair


@lru_cache(None)
def power(d,L,W):
    """Interval for d^(L/W) via binary range reduction."""
    if not L or d==1:
        return F(1),F(1)
    if L==W:
        return F(d),F(d)
    low,high = (x*F(L,W) for x in lg(d))
    n = low.__floor__()
    a = ((low-n)*LN2[0]*UNIT).__floor__()
    b = ((high-n)*LN2[1]*UNIT).__ceil__()
    return F(exponent(a,False)<<n,UNIT),F(exponent(b,True)<<n,UNIT)


def sign(a,b):
    if a[1] < b[0]:
        return -1
    if b[1] < a[0]:
        return 1
    if a == b:
        return 0
    raise ArithmeticError((a,b))


@lru_cache(None)
def values(d,K,W,L):
    assert 0 <= L <= W and 1 <= K < d
    h = lg(d)
    exact = scaled(h[0]*(W+L),h[1]*(W+L))
    if not L:
        return exact,exact,exact
    b = lg(d*d-K)
    path = scaled(*((W-L)*h[i]+L*b[i] for i in (0,1)))
    if W == L:
        joint = path
    else:
        full = power(d,L,W)
        partial = power(d-K,L,W)
        joint = scaled(*(W*lg((d-1)*full[i]+partial[i])[i] for i in (0,1)))
    assert joint[1] <= path[0] or joint == path
    assert path[1] < exact[0]
    with localcontext() as ctx:
        ctx.prec = 75
        t = D(L)/W
        v = W*((d-1)*D(d)**t+D(d-K)**t).ln()/D(2).ln()
        assert D(joint[0])/UNIT-D("1e-56") <= v <= D(joint[1])/UNIT+D("1e-56")
    return exact,joint,path


def columns(v):
    return {tag+"_"+s:p for tag,z in zip(("exact","joint","path"),v)
            for s,p in zip(("lo","hi"),decimal_pair(z))}


def exhaustive(out,limit=16):
    # Every distinct triple has either the center form or 1 <= L < W.
    # For a fixed W there are 2(W-1) ordered central triples with minimum
    # coordinate 0, and 4 triples for each possible positive L.
    patterns,coords = {}, []
    for W in range(2,limit+1):
        for a in range(W+1):
            for b in range(W+1):
                for c in range(W+1):
                    if len({a,b,c})!=3 or min(a,b,c)!=0 or max(a,b,c)!=W:
                        continue
                    L = abs(a-b)+abs(c-b)-W
                    assert 0 <= L < W
                    patterns[W,L] = patterns.get((W,L),0)+1
                    coords.append(dict(A=a,B=b,C=c,W=W,L=L))
    for (W,L),n in patterns.items():
        assert n == (4 if L else 2*(W-1))
    assert len(coords)==3*limit*(limit-1)
    save(out/"triples.csv",coords)
    entries, pairs, result = [],[],[]
    choices = sorted(patterns)
    for W,L in choices:
        entries.append(dict(W=W,L=L,multiplicity=patterns[W,L],**columns(values(2,1,W,L))))
    for p,q in combinations(choices,2):
        a,b = values(2,1,*p), values(2,1,*q)
        g,j,h = [sign(t,v) for t,v in zip(a,b)]
        assert (g==0) == (sum(p)==sum(q))
        assert j and h
        pairs.append(dict(W1=p[0],L1=p[1],W2=q[0],L2=q[1],exact=g,joint=j,path=h,
                          reversal=int(g*j<0), opposite=int(g*j<0 and j*h<0)))
    for bound in range(2,limit+1):
        rows = [r for r in pairs if r["W2"]<=bound]
        result.append(dict(max_span=bound,normalized_triples=3*bound*(bound-1),
            classes=sum(k[0]<=bound for k in choices),class_pairs=len(rows),
            reversals=sum(r["reversal"] for r in rows),
            path_disagreements=sum(r["joint"]*r["path"]<0 for r in rows),
            reversals_disagreeing_with_path=sum(r["opposite"] for r in rows)))
    save(out/"classes.csv",entries)
    save(out/"class_pairs.csv",pairs)
    save(out/"minimality.csv",result)
    first = min(r["W2"] for r in pairs if r["reversal"])
    opposite = min(r["W2"] for r in pairs if r["opposite"])
    return dict(limit=limit,classes=len(choices),pairs=len(pairs),first=first,
                first_reversal_disagreeing_with_path=opposite,final=result[-1])


# (alphabet, K, common BC length, left A distance, right A distance).
# Place B at 0, C to its right and move A from the left to the right.
EXAMPLES = (
    ("parallel",2,1,3,2,3),
    ("distinct",2,1,3,3,4),
    ("opposite",2,1,7,6,9),
    ("ternary",3,1,9,12,13),
    ("four",4,1,21,26,27),
    ("eight",8,1,132,132,133),
    ("sixteen",16,1,708,721,722),
)


def examples(out):
    data = []
    for name,d,K,c,left,right in EXAMPLES:
        before = values(d,K,left+c,0)
        after = values(d,K,right,c)
        assert sign(before[0],after[0])==-1 and sign(before[1],after[1])==1
        assert sign(before[2],after[2])==(1 if name in ("parallel","distinct") else -1)
        for plan,a,prices in (("P",-left,before),("Q",right,after)):
            data.append(dict(name=name,plan=plan,d=d,K=K,A=a,B=0,C=c,**columns(prices)))
    save(out/"placements.csv",data)
    return len(data)//2


def first_parallel(d,K):
    # Price of the chain is (2L-1) log d. Parallel price is L log(d^2-K).
    def ok(L):
        return d**(2*L-1) > (d*d-K)**L
    lo,hi = 1,2
    while not ok(hi):
        lo,hi = hi,2*hi
    while lo+1<hi:
        mid = (lo+hi)//2
        if ok(mid):
            hi=mid
        else:
            lo=mid
    assert ok(hi) and not ok(hi-1)
    return hi


def scaling(out):
    rows = []
    for d in (2,3,4,8,16,32,64):
        for K in sorted({1,d-1}):
            L = first_parallel(d,K)
            p,q = values(d,K,2*L-1,0),values(d,K,L,L)
            assert sign(p[0],q[0])==-1 and sign(p[1],q[1])==1
            rows.append(dict(d=d,K=K,parallel_length=L,chain_span=2*L-1,
                             gap_lo=decimal_pair((p[1][0]-q[1][1],p[1][1]-q[1][0]))[0]))
    save(out/"scaling.csv",rows)
    return len(rows)
