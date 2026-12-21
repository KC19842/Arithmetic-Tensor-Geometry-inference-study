"""Unconditional two-block polynomial filter. Search proposes, rational endpoints certify."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import log2,isqrt
from certify import (check,EPS,div,lg,h,print_up,upper_ratio,table,widths,radii,SCALE)

DEN=10**8


def shape(n,types):
    """Return the extremal support in sixteenths for a direct histogram."""
    check(n in (2,4,8))
    r=8-8//n
    spans=[]
    extra=False
    for (dx,m,mask),count in types:
        if dx==12:
            check(n==8 and (m,mask)==(1,1) and count>0)
            extra=True
            continue
        check(dx==16 and m==n and count>0 and 0<mask<1<<n)
        ys=[-r+(16//n)*i for i in range(n) if mask>>i & 1]
        spans.append((ys[0],ys[-1]))
    lo,hi=max(set(spans),key=lambda ab:(upper_ratio(*ab,r),ab))
    check(min(a for a,_ in spans)==-r and max(b for _,b in spans)==r)
    # The extra support has width 3/4, smaller than any direct label.
    return n,lo,hi,int(extra)


def parameters(n,lo,hi,extra=0):
    r=8-8//n
    side=upper_ratio(-r,-8//n,r)
    if extra:
        check(n==8)
        # Add (12,0) to the lower group. It lies just outside the half triangle.
        # Boundary in units of 1/16 passes through A, -7, -1, (12,0), A.
        edge=F(isqrt(17*SCALE**2)+1,SCALE)
        side=max(side,(radii(7)[1]+6+edge+12)/(32*widths(-7,7)[0]))
    return upper_ratio(lo,hi,r),side


def seek(b,r):
    """Only proposal generation uses floating point. Safe to replace with fixed fractions."""
    b,r=float(b),float(r)
    def rate(c):
        d=1-2*c-float(EPS)
        L,R=0.,.5
        if b<=r:
            return -b*log2(c),0.
        for _ in range(53):
            x=(L+R)/2
            if b*log2(c*x/(d*(1-x)))+r*log2((2-x)/x)>0:
                R=x
            else:
                L=x
        x=(L+R)/2
        H=lambda q:-q*log2(q)-(1-q)*log2(1-q)
        return -b*((1-x)*log2(c)+x*log2(d)+H(x))+2*r*H(x/2),x
    l,u=.2,.35
    for _ in range(52):
        c=(l+u)/2
        val,x=rate(c)
        if val>1-b*log2(1-c-float(EPS)):
            l=c
        else:
            u=c
    return tuple(F(round(y*DEN),DEN) for y in (c,x))


def endpoints(b,r,c0,x,c1=F(7,20)):
    """For c in [c0,c1] the logged terms are convex. Test both endpoints."""
    check(0<c0<c1<(1-EPS)/2 and 0<=x<=F(1,2))
    selector=2*r*h(x/2)
    def inside(c):
        return b*div(x,c,1-2*c-EPS)+selector
    return (1+b*lg(1/(1-c0-EPS)),inside(c0),inside(c1),b*lg(1/c1))


@lru_cache(None)
def certificate(n,lo,hi,extra=0):
    b,r=parameters(n,lo,hi,extra)
    c0,x=seek(b,r)
    terms=endpoints(b,r,c0,x)
    # Round once to a short decimal that is still an upper bound.
    bound=F(print_up(max(terms)))
    check(max(terms)<=bound and bound-max(terms)<F(1,10**15))
    return dict(readers=n,extra=extra,lo=lo,hi=hi,b_up=print_up(b),r_up=print_up(r),switch=str(c0),
                active=str(x),below=print_up(terms[0]),left=print_up(terms[1]),
                right=print_up(terms[2]),above=print_up(terms[3]),loss_up=print_up(bound))


def collect(panels,out):
    counts=Counter()
    for panel in panels:
        for plans in panel.values():
            for c in plans:
                if c.common==((0,0),):
                    counts[shape(c.n,c.types)]+=1
    rows=[dict(certificate(*k),histograms=cnt) for k,cnt in sorted(counts.items())]
    table(out/"split.csv",rows)
    full=[r for r in rows if r["b_up"]=="1.000000000000000"]
    check(len(full)==4)
    return full
