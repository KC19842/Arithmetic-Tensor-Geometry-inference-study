"""Two local polynomials and a selector on a triangle. All certification is rational."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from certify import EPS,check,lg,logs,print_up,widths,read,table,SCALE

# Proposals in millionths for the first and second weights at A and the hub x-coordinate.
PROFILES={
    (2,1000):(274587,92876,720916),
    (4,1000):(323222,91971,606666),
    (8,1000):(347626,90709,555313),
    (8,945):(296938,68108,520386),
    (8,895):(251274,39682,487811),
    (4,893):(214986,29578,538629),
}


def root_upper(u):
    k=isqrt(int(u*SCALE*SCALE))
    check(F(k*k,SCALE*SCALE)<=u<F((k+1)**2,SCALE*SCALE))
    return F(k+1,SCALE)


def efficiency(cost):
    """Return a lower bound for 2^-cost by rational bisection in log space."""
    check(0<cost<30)
    lo,hi=1,10**16
    while lo+1<hi:
        j=(lo+hi)//2
        if logs(F(j,10**16))[1]<=-cost:
            lo=j
        else:
            hi=j
    ans=F(lo,10**16)
    check(logs(ans)[1]<=-cost)
    return ans


@lru_cache(None)
def certificate(n,b_milli):
    b=F(b_milli,1000)
    x,z,o=(F(v,10**6) for v in PROFILES[n,b_milli])
    y=8-8//n
    D=widths(-y,y)[0]
    a=o/D
    r=root_upper((1-o)**2+F(y,16)**2)/D
    A=(1-x-z,x,z)
    B=(1-(x+z)/2,x/2,z/2)
    check(1>A[0]>=A[1]>=A[2]>0 and 1>B[0]>=B[1]>=B[2]>0)
    costs=tuple(a*lg(1/A[j])+r*lg(1/(B[0]*B[j])) for j in range(3))
    e0,e1,e2=(efficiency(cost/b) for cost in costs)
    e=efficiency(1/b)
    # Row counts imply d >= 1-2c-epsilon, u >= 2-3c-2d-epsilon.
    slope=e0-2*e1+e2
    check(slope>0 and e1>=2*e2)
    # Affine lower bounds on efficiency of this proof and the two-product proof.
    intercept=e1-(e1-e2)*EPS
    switch=(e*(1-EPS)-intercept)/(slope+e)
    check(0<switch<1)
    mass=e*(1-switch-EPS)
    check(mass==intercept+slope*switch)
    return dict(readers=n,bound_b=str(b),weight1=str(x),weight2=str(z),hub=str(o),
                distance_a_up=print_up(a),distance_r_up=print_up(r),
                zero=str(e0),one=str(e1),two=str(e2),ordinary=str(e),
                slope=str(slope),intercept=str(intercept),switch=str(switch),mass_lower=str(mass),
                loss_up=print_up(b*lg(1/mass)))


@lru_cache(None)
def best(n,b):
    return min((certificate(m,k) for m,k in PROFILES if m==n and b<=F(k,1000)),
               key=lambda rec:F(rec["loss_up"]))


def collect(out):
    schedule=[certificate(*v) for v in PROFILES]
    table(out/"marker_profiles.csv",schedule)
    full=[r for r in schedule if r["bound_b"]=="1"]
    check(len(full)==3 and all(F(r["loss_up"])<F(31,20) for r in full))
    rows=[]
    for r in read(out/"split.csv"):
        n=int(r["readers"])
        b=F(r["b_up"])
        m=best(n,b)
        v=min(F(m["loss_up"]),F(r["loss_up"]))
        rows.append(dict(readers=n,lo=r["lo"],hi=r["hi"],extra=r["extra"],
                        histograms=r["histograms"],label_ratio=r["b_up"],profile=m["bound_b"],
                        split_up=r["loss_up"],marker_up=m["loss_up"],best_up=print_up(v)))
    table(out/"marker_shapes.csv",rows)
    return full
