"""Necessary conditions for structured retrieval. Python 3.11+, standard library.

Contract in THEORY.md. True excludes under the stated hypotheses. False only
means unresolved. 'square' accepts a count upper bound, never a sample count.
"""
from dataclasses import dataclass
from math import sqrt,log2,exp2,isqrt,floor
from fractions import Fraction

GUARD=1e-10
@dataclass(frozen=True)
class Proposal:
    n:int
    m:int
    v:int
    b:int
    q:int
    eps:Fraction
    def __post_init__(self):
        if any(type(t)!=int for t in (self.n,self.m,self.v,self.b,self.q)):
            raise TypeError('integer widths and grid parameters required')
        if not (1<=self.n<=128 and 0<min(self.m,self.v) and max(self.m,self.v)<=1<<256
                and 0<=self.b<=128 and 1<=self.q<=128):
            raise ValueError('Invalid proposal')
        if not isinstance(self.eps,Fraction) or not 0<=self.eps<1:
            raise ValueError('Use an exact Fraction in [0,1)')
    @property
    def support(self):
        return (self.eps.numerator << (self.n+self.b))**2 // self.eps.denominator**2

def conventional(p):
    d=1<<p.n
    a,c=max(p.m,p.v),min(p.m,p.v)
    k=max(1,min(d,isqrt(a//c)))
    cap=min((a+c*r*r)/(r*d) for r in (k,min(k+1,d)))
    e=float(p.eps)
    det=(1-e*e)*(p.q-log2(1+e))/(p.q+p.b)
    # A restriction can be chosen with <= support*r/d nonzero errors.
    grid=1-p.support/(d*d)
    if cap+GUARD<max(det,grid):
        return 'rank'
    if a+c==d and a!=c and p.support<d-1:
        return 'boundary'
    return ''

def feng(p):
    # Midpoint placement of the two banks. Gap is normalized by semiperimeter.
    a=log2(p.m)/(2*p.n)
    z=log2(p.v)/(2*p.n)
    if a*a+z*z>=1:
        return False
    s,t=sqrt(1-a*a),sqrt(1-z*z)
    lam=2*p.n*(1-sqrt((1+a*t+s*z)/2))/sqrt(1+s*t+a*z)-1
    b=p.b if p.eps else 0
    e=float(p.eps)
    for k in (1,2,3,4):
        gap=lam-log2(k)
        if gap<=GUARD: break
        alpha=log2(1+3*e**k)
        beta=k*b/(p.q+k*b)
        theta=1-alpha-beta
        if theta<=1e-12:continue
        entropy=-sum(x*log2(x) for x in (theta,alpha,beta) if x>0)
        if theta*gap>entropy+GUARD:return True
    return False

def price_ratio(n,w):
    target=sqrt(2)*n
    z=min(log2(w)/2,n/sqrt(2))
    return exp2(z+sqrt(n*n-z*z)-target)

def margin(p):
    """Dimensionless margin. Positive beats the necessary sum inequality."""
    return (1-price_ratio(p.n,p.m)-price_ratio(p.n,p.v)
            -p.support*exp2(-sqrt(2)*p.n))

def square(p):
    return margin(p)>GUARD

def reject(p,method='S'):
    if method not in ('R','F','S'):raise ValueError(method)
    if conventional(p):return True
    if method in ('F','S') and feng(p):return True
    return method=='S' and square(p)

def proposals(n,panel):
    d=1<<n
    tolerances={'tight':(1024,),'loose':(128,),'shared':(1024,128)}[panel]
    return [Proposal(n,k*d*m//32,k*d*(8-m)//32,1,7,Fraction(1,tol))
            for k in range(2,13) for m in (2,3,4) for tol in tolerances]

def widths(items,method):
    return {p.m+p.v for p in items if not reject(p,method)}
