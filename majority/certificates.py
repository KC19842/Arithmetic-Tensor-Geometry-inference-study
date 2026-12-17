"""One-sided, integer-only witnesses for the support-based square test.

The evidence is conditional on the mathematical inequalities in THEORY.md.
All exponent endpoints are dyadic fractions, and all rounding is outward.
No transcendental functions are used. False means inconclusive.
"""
from functools import lru_cache
from math import isqrt
from bounds import Proposal

SCALE=1<<112

def ceil_sqrt(n):
    return 1+isqrt(n-1) if n else 0

@lru_cache(None)
def roots_at(depth):
    """Enclose 2^(1/2^depth) after multiplication by SCALE."""
    if depth==0:
        return 2*SCALE,2*SCALE
    lo,hi=roots_at(depth-1)
    return isqrt(lo*SCALE),ceil_sqrt(hi*SCALE)

@lru_cache(None)
def enclose_exp(power,depth):
    """Enclose SCALE * 2^(power/2^depth) using repeated square roots."""
    whole,frac=divmod(power,1<<depth)
    lo=hi=SCALE<<whole
    for i in range(1,depth+1):
        if frac & (1<<(depth-i)):
            l,h=roots_at(i)
            lo=lo*l//SCALE
            hi=(hi*h+SCALE-1)//SCALE
    return lo,hi

@lru_cache(None)
def branch_ceiling(n,w,depth):
    q=1<<depth
    # h/q is an upper bound on log2(w)/2 since h=ceil(log2(w^(q/2))).
    h=(pow(w,q//2)-1).bit_length()
    nq=n*q
    # f(z)=z+sqrt(n^2-z^2) increases up to z=n/sqrt(2).
    if 2*h*h>=nq*nq:
        top=ceil_sqrt(2*nq*nq)
    else:
        top=h+ceil_sqrt(nq*nq-h*h)
    return enclose_exp(top,depth)[1]

def witness(p:Proposal):
    """Return a positive integer lower margin divided by SCALE, or None."""
    for depth in (8,12,16):
        q=1<<depth
        t=isqrt(2*(p.n*q)**2)
        lower=enclose_exp(t,depth)[0]
        cap1=branch_ceiling(p.n,p.m,depth)
        cap2=branch_ceiling(p.n,p.v,depth)
        delta=lower-cap1-cap2-p.support*SCALE
        if delta>0:
            return dict(depth=depth,lower=lower,upper_first=cap1,upper_second=cap2,
                        support=p.support,scale=SCALE,margin_numerator=delta)
    return None

if __name__=='__main__':
    import json
    from fractions import Fraction
    print(json.dumps(witness(Proposal(21,1<<20,1<<20,1,7,Fraction(1,1024))),indent=2))
