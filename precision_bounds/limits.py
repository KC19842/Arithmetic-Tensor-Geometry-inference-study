"""Rational interval checks for the matrix bounds. Standard-library Python."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT/"separability"))
from io_utils import save
from bounds import lg, ln_segment

LN = ln_segment(F(2))
E_LO = sum(F(1,factorial(i)) for i in range(35))
E_HI = E_LO+F(2,factorial(35))
assert F(8,3)<E_LO<E_HI<3 and F(2,3)<LN[0]<LN[1]<1
Q=26
V=F(1,(1<<(2*Q))-1)


def root(x):
    p=1<<140
    a=isqrt((p*p*x.numerator)//x.denominator)
    assert F(a,p)**2<=x<F(a+1,p)**2
    return F(a,p),F(a+1,p)


@lru_cache(None)
def envelope(c):
    """Outward bounds for max x log2(c/x) for 0<=x<=1."""
    assert c>0
    if c<E_LO:
        return c/(E_HI*LN[1]),c/(E_LO*LN[0])
    if c>E_HI:
        return lg(c)
    raise ArithmeticError("Cannot resolve branch")


@lru_cache(None)
def fractions(q,b,v):
    """Certified bounds on the required fraction of the original cut rank."""
    assert 0<v<1 and q>=1 and b>=0
    z=v/(1-v)
    a,c=root(z)
    atg=((1-v)*(q-lg(1+c)[1])/(q+b),(1-v)*(q-lg(1+a)[0])/(q+b))
    if b<q:
        return dict(atg=atg)
    assert q%2==0, "The tabulated square bound uses even q"
    f,g=envelope(v*(1<<(2*b-q//2)))
    simple=F(1,2)-g/q,F(1,2)-f/q
    f,g=envelope(z*(1<<(2*b-q)))
    inverse=((1-v)*(1-(g+c/LN[0])/q)/2,(1-v)*(1-(f+a/LN[1])/q)/2)
    return dict(atg=atg,square=simple,minor=inverse)


def ratio(j):
    return F(15,16)**j


def boundary(j,kind,q=Q,v=V):
    """First bit count where this particular test no longer excludes the target."""
    target=ratio(j)
    b=0 if kind=="atg" else q
    while b<q*8+25:
        lo,hi=fractions(q,b,v)[kind]
        if hi<=target:
            return b
        if lo<=target:
            raise ArithmeticError("Insufficient precision")
        b+=1
    raise ArithmeticError("Increase search range")


def compute(out):
    table=[]
    for j in range(11,18):
        nums={name:boundary(j,name) for name in ("atg","square","minor")}
        upper=Q*((16**j+15**j-1)//15**j-1)
        assert max(nums.values())<=upper
        table.append(dict(labels=j,rank_numerator=15**j,rank_denominator=16**j,
            **nums,combined=max(nums.values()),grouped_upper=upper))
    save(out/"limits.csv",table)
    grid=[]
    for b in range(26,53):
        results=fractions(Q,b,V)
        fields={}
        for name,(lo,hi) in results.items():
            assert hi-lo < F(1,10**24)
            fields[name+"_lo"]=str((max(lo,0)*10**18).__floor__())
            fields[name+"_hi"]=str((max(hi,0)*10**18).__ceil__())
        top=max(r[0] for r in results.values())
        j=0
        while ratio(j+1)>=top:
            j+=1
        assert ratio(j)>=max(r[1] for r in results.values())
        grid.append(dict(b=b,max_not_excluded=j,**fields))
    save(out/"fractions.csv",grid)
    sensitivity=[]
    for q in (4,8,12,16,20,24,26,32,40,52,64):
        for j in (11,12,13,14):
            v=F(1,(1<<(2*q))-1)
            nums={name:boundary(j,name,q,v) for name in ("atg","square","minor")}
            # The two elementary inequalities are used only for b>=q.
            # If the manuscript has not already excluded b<q, avoid a claim
            # about a stronger minimum at those smaller grids.
            lower=max(nums.values()) if nums["atg"]>=q else nums["atg"]
            sensitivity.append(dict(q=q,m=j,**nums,combined=lower,grouped_upper=2*q))
            assert lower<=2*q
    save(out/"moduli.csv",sensitivity)
    budgets=[]
    for k in (1,2,4,8,16,32,64,128,256,1024,1<<16,1<<20,1<<22):
        v=V*k*k
        nums={name:boundary(11,name,Q,v) for name in ("atg","square","minor")}
        lower=max(nums.values()) if nums["atg"]>=Q else nums["atg"]
        budgets.append(dict(relative_norm_multiplier=k,**nums,combined=lower))
    save(out/"tolerance.csv",budgets)
    return table
