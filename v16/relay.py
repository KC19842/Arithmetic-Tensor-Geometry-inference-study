"""Rigorous certificates for the entropy cover and one-reader interpolation bounds.

The trial schedule search uses binary64 only to propose integer fractions. The
checker below proves each statement with rational logs and tangent bounds.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import log2
from evidence import require,write
from geometry16 import S,A,width,radius,support
from residuals import EPS
from bounds16 import ln_interval,UNCONDITIONAL,RANK

PREC=10**15
# a and s upper-bound the A-to-B distance and remote width, in full widths.
# b upper-bounds the relative width of a label outside B's view.
SHAPES={2:(805,391,805),4:(741,520,893),8:(714,573,945)}
GRID=40
ALPHA=F(1,3)
BETA=F(5,4)


@lru_cache(None)
def enclosure(x):
    """log2(x) in units of bits, for any positive rational x."""
    x=F(x)
    require(x>0)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**k:
        k-=1
    x/=F(2)**k
    if x==1:
        return F(k),F(k)
    require(1<x<2)
    a,b=ln_interval(x,24)
    c,d=ln_interval(F(2),24)
    lo=F((PREC*a)//d,PREC)+k
    hi=F((PREC*b/c).__ceil__(),PREC)+k
    require(hi-lo<=F(2,PREC))
    return lo,hi


def lg(x):
    return enclosure(x)[1]


def term(m,p):
    if m==0:
        return F()
    require(p>0)
    return m*lg(m/p)


def h_upper(x):
    return sum(p*lg(1/p) for p in (x,1-x) if p)


def geometry(n):
    a,s,b=(F(x,1000) for x in SHAPES[n])
    y=8-8//n
    w=width(16,-y,y)[0]
    require(a*w>=F(radius(16,y)[1],16))
    require(s*w>=y*S//8)
    # A non-B label is contained in the triangle omitting the top endpoint.
    require(b*w>=width(16,-y,y-16//n)[1])
    return a,s,b


def entropy(x):
    return -x*log2(x) if x else 0.


@lru_cache(None)
def propose_j(n,t):
    if not t:
        return 0
    a,s,_=SHAPES[n]
    l,h=0.,t
    for _ in range(48):
        j=(l+h)/2
        if s*log2((1-j)/j)>a*log2((2*t-j)/(t-j)):
            l=j
        else:
            h=j
    return round((l+h)/2*10**9)


@lru_cache(None)
def choices(n):
    # Cache possible type fractions so the selector needs no nonlinear optimizer.
    a,s,_=[v/1000 for v in SHAPES[n]]
    pool=[]
    for i in range(0,51):
        f=i/100
        for l in range(0,31):
            t=l/100
            j=propose_j(n,t)/10**9
            base=(a*(entropy(f)+entropy(1-f)+entropy(t)+entropy(t-j)-entropy(2*t-j))
                  +s*(entropy(j)+entropy(1-j))-entropy(1-f-t)-entropy(f)-entropy(t))
            pool.append((base,i,l))
    return pool


def propose_schedule(n,lo,hi):
    def objective(x):
        base,i,l=x
        if (lo==0 and i) or (hi==1 and l):
            return 1e4
        return base+max(-(i*log2(z) if i else 0)-(l*log2(1-z) if l else 0)
                        for z in (lo,hi))/100
    _,i,l=min(choices(n),key=objective)
    return i,l,propose_j(n,l/100)


@lru_cache(None)
def tangent(n,f,t,u):
    # s*h(j)+a*L(t,t-j) is concave. Upper-bound its tangent at u over [0,t].
    a,s,_=geometry(n)
    require(0<=f and 0<=t and f+t<=1)
    header=a*h_upper(f)
    if not t:
        require(u==0)
        return header
    require(0<u<t)
    def line(j):
        return (s*(j*lg(1/u)+(1-j)*lg(1/(1-u)))
              + a*(t*lg((2*t-u)/t)+(t-j)*lg((2*t-u)/(t-u))))
    return header+max(line(0),line(t))


def certify(n,lo,hi,i,k,j):
    f,t,u=F(i,100),F(k,100),F(j,10**9)
    rate=tangent(n,f,t,u)
    # For fixed counts the cover loss is convex in the unknown flip share.
    def charge(x):
        return rate+term(1-f-t,F(1,3))+term(f,x/3)+term(t,(1-x)/3)
    return max(charge(lo),charge(hi))


@lru_cache(None)
def regimes(n):
    rows=[]
    for g in range(GRID):
        lo,hi=F(g,GRID),F(g+1,GRID)
        i,k,j=propose_schedule(n,float(lo),float(hi))
        value=certify(n,lo,hi,i,k,j)
        rows.append(dict(warps=n,lambda_from=str(lo),lambda_to=str(hi),
                    f_hundredths=i,t_hundredths=k,tangent_billionths=j,
                    upper_femto=(value*PREC).__ceil__()))
    return rows


@lru_cache(None)
def uniform_bound(n):
    bound=F(max(row["upper_femto"] for row in regimes(n)),PREC)
    require(bound<F(3,2))
    return bound


def classifier_check():
    # On [x,y] the linear factor is decreasing and the series increasing.
    lower=[]
    for i in range(128):
        x,y=F(i,128),F(i+1,128)
        lower.append((BETA+(2*ALPHA-BETA)*y)*(1+x**2/3+x**4/5))
    require(min(lower)>1)
    return min(lower)


def adjusted(n,clean,dirty):
    # Actual type charge at lower mass bounds. The logged correction is
    # constant in lambda within each interval, and can have either sign.
    c,d=lg(1/(3*clean)),lg(1/(3*dirty))
    return max(F(r["upper_femto"],PREC) + c + (d-c)*F(r["f_hundredths"]+r["t_hundredths"],100)
               for r in regimes(n))


@lru_cache(None)
def dichotomy(n):
    a,s,b=geometry(n)
    C=uniform_bound(n)
    classifier_check()
    require(BETA/(1-b)>2)
    # Find a rational switch point, with the two branches priced independently.
    def branches(k):
        T=F(k,10**7)
        deficit=(3*T-1+EPS)/(1-b)
        c=1-2*T-EPS-ALPHA*deficit
        d=4*T-1+EPS-BETA*deficit
        require(0<c<1 and 0<d<1)
        return lg(1/T),adjusted(n,c,d),c,d
    lo,hi=3333334,3370000
    for _ in range(20):
        if hi<=lo+1:
            break
        m=(lo+hi)//2
        x,y,_,_=branches(m)
        if x>y:
            lo=m
        else:
            hi=m
    j=min((lo,hi),key=lambda k:max(branches(k)[:2]))
    x,y,c,d=branches(j)
    require(max(x,y)<UNCONDITIONAL)
    return dict(warps=n,a=str(a),s=str(s),b=str(b),uniform=str(C),switch=str(F(j,10**7)),
                captured_clean=str(c),captured_dirty=str(d),simple=str(x),relay=str(y),bound=str(max(x,y)))


@lru_cache(None)
def narrow_cost(b):
    """Simple per-label covers. The crossover solves b*log((1-x)/x)=1."""
    x0=(1-float(EPS))/(1+2**(1/float(b)))
    x=F(round(x0*10**11),10**11)
    require(0<x<1-EPS)
    return max(b*lg(1/x),1+b*lg(1/(1-x-EPS)))


def price(c):
    if not c.common:
        return UNCONDITIONAL,"prior_only"
    lo=width(16,-8+8//c.n,8-8//c.n)[0]
    b=min(F(1),F(max(support(key)[1][1] for key,_ in c.types),lo))
    options=[(UNCONDITIONAL,"polynomial"),(narrow_cost(b),"label_cover")]
    if not c.overlap_bits:
        options.append((RANK,"consistent"))
    if c.common==(A,):
        options.append((F(dichotomy(c.n)["bound"]),"relay_dichotomy"))
    return min(options)


def run(out):
    write(out/"relay_grid.csv",[r for n in SHAPES for r in regimes(n)])
    cert=[dichotomy(n) for n in SHAPES]
    write(out/"relay_bounds.csv",cert)
    return cert
