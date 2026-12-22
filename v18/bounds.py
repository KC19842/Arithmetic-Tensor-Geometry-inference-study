"""Outward certificates for a product code with one additive refinement.

All proposed geometric weights enter as integers. The old marker argument
gets its own weights for the new intersection. No optimizer is required.
"""
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt
from certify import SCALE, EPS, check, lg, widths, print_up, table
from markers import efficiency

# Readers, label-width cap in thousandths. Entries are in ten millionths.
# x,z and first hub for ternary markers, u and second hub for binary markers.
PROPOSALS = {
    (2,1000):(2285613,1030894,7060983,1261109,6605159),
    (4,1000):(2655817,1053987,5797900,1312804,4953963),
    (4,893):(2086740,307281,5342453,254946,3402369),
    (8,1000):(2841811,1057819,5212408,1329786,4130359),
    (8,945):(2650536,744579,5009774,827665,3530988),
    (8,895):(2398324,420515,4795736,389120,2711826),
}


def wire(n,hub):
    y = 8-8//n
    w = widths(-y,y)[0]
    d = (1-hub)**2+F(y,16)**2
    k = isqrt(int(d*SCALE*SCALE))
    check(k*k <= d*SCALE*SCALE < (k+1)**2)
    return hub/w, F(k+1,SCALE)/w


def charges(n,hub,weights):
    a,r = wire(n,hub)
    P = (1-sum(weights),*weights)
    B = (1-sum(weights)/2,*(v/2 for v in weights))
    check(all(1>p>=q>0 for V in (P,B) for p,q in zip(V,V[1:])))
    R = tuple(a*lg(1/p)+r*lg(1/(B[0]*v)) for p,v in zip(P,B,strict=True))
    check(all(x<y for x,y in zip(R,R[1:])))
    return R


def automatic(base,extra,b):
    # Both efficiencies increase in p=2^-base at a fixed increment extra.
    # Use a lower bound on p for p/(1+p), and outward upper charges.
    p = efficiency(base)
    G = lg((1+p)/p)
    check(extra>0)
    return efficiency(G/b),efficiency((G+extra)/b)


def dual(e,g,b):
    # Mix two *lower bounds on efficiency*, pointwise for every residual.
    # On the no-discard, saturated-energy edge of the simplex, the first
    # line rises with the clean fraction and the second falls. Off that
    # edge use only the mixed inequality, including the cost of discards.
    sa=e[0]-2*e[1]+e[2]
    sb=g[0]-2*g[1]+g[2]
    check(sa>0>sb and e[0]>e[1]>e[2]>0 and g[0]==g[1]>g[2]>=0)
    lam=-sb/(sa-sb)
    check(0<lam<1)
    m=tuple(lam*x+(1-lam)*y for x,y in zip(e,g,strict=True))+(F(0),)
    slope=m[1]-m[0]
    check(slope<0 and m[2]==m[0]+2*slope and m[3]>=m[0]+3*slope)
    mass=m[0]+(1+EPS)*slope
    # Independent primal calculation at the common worst frequency.
    A=e[1]-(e[1]-e[2])*EPS
    B=g[1]-(g[1]-g[2])*EPS
    c=(B-A)/(sa-sb)
    prob=(c,1-2*c-EPS,c+EPS)
    check(0<min(prob) and sum(prob)==1)
    check(mass==A+sa*c==B+sb*c and 0<mass<1)
    for v in (e,g):
        check(sum(p*r for p,r in zip(prob,v,strict=True))==mass)
    return dict(mix=str(lam),clean_switch=str(c),mass_lower=str(mass),loss_up=print_up(b*lg(1/mass)))


@lru_cache(None)
def certificate(n,b_milli):
    b=F(b_milli,1000)
    x,z,o,u,v=(F(w,10**7) for w in PROPOSALS[n,b_milli])
    ternary=charges(n,o,(x,z))
    e=tuple(efficiency(c/b) for c in ternary)
    s,t=charges(n,v,(u,))
    # t is an upper enclosure, so subtract a lower enclosure for s or
    # compute the positive difference directly to avoid inward rounding.
    a,r=wire(n,v)
    difference=a*lg((1-u)/u)+r*lg((2-u)/u)
    d,f=automatic(s,difference,b)
    g=(d,d,f)
    check(t>s and d>2*f>0)
    dual_cert=dual(e,g,b)
    return dict(readers=n,b=str(b),x=str(x),z=str(z),hub3=str(o),u=str(u),hub2=str(v),
                e0=str(e[0]),e1=str(e[1]),e2=str(e[2]),g0=str(d),g1=str(d),g2=str(f),
                C0_up=print_up(s),increment_up=print_up(difference),**dual_cert)


@lru_cache(None)
def best(n,cap):
    return min((certificate(m,k) for m,k in PROPOSALS if m==n and 1000*cap<=k),
               key=lambda row:F(row["loss_up"]))


def run(out):
    rows=[certificate(*k) for k in PROPOSALS]
    table(out/"profiles.csv",rows)
    check(F(certificate(8,1000)["loss_up"])<F("1.500951"))
    return {str(n):certificate(n,1000)["loss_up"] for n in (2,4,8)}
