"""Two-site comparisons at fixed relative error, modulus and rank target."""
from fractions import Fraction as F
from math import isqrt
from exponents import Q, Q_BITS, D, save, lg

EPS2 = F(1,Q**2-1)


def log_sqrt_increment(den):
    # 1/sqrt(den) via integer square roots with exact outward rounding.
    u=1<<110
    a=isqrt(u*u//den)
    assert den*a*a<=u*u<den*(a+1)**2
    return lg(1+F(a,u))[0],lg(1+F(a+1,u))[1]


atg_log = log_sqrt_increment(Q*Q-2)
det_log = log_sqrt_increment(Q*Q-1)
ATG = tuple((1-EPS2)*(Q_BITS-t) for t in atg_log[::-1])
DET = tuple(Q_BITS-t for t in det_log[::-1])


def fractional_floor(bounds,d,r):
    # Smallest integer b not excluded by this necessary condition.
    lo,hi = ((a*d/r-Q_BITS).__ceil__() for a in bounds)
    assert lo==hi
    return lo


def energy_cap(d,b):
    return (d*EPS2*(1<<(2*b))).__floor__()


def count_limit(b):
    m=0
    ratio=F(1)
    while (ratio*F(15,16))*(Q_BITS+b)>=ATG[1]:
        m += 1
        ratio *= F(15,16)
    assert ratio*(Q_BITS+b)>=ATG[1]
    assert ratio*F(15,16)*(Q_BITS+b)<ATG[0]
    return m


def sharp(m):
    # A disjoint triple at b=25 needs two small entries per lost rank.
    # V7's energy lower bound applies at these dimensions when m<=4.
    d,r = D**m, (D-1)**m
    h=d-r
    if m<=2:
        assert 3*h<=d and 2*h<=energy_cap(d,25)
        opt,kind=25,"triples"
    else:
        assert 2*h<=d and h<=energy_cap(d,26)
        opt,kind=26,"pairs"
    for b in range(opt):
        cap=energy_cap(d,b)
        if cap<h:
            continue
        assert cap<1<<(2*b)
        if b==0:
            assert cap==0
        else:
            assert cap < h*((Q_BITS+b-1)//b)
    return opt,kind


def study(out):
    data=[]
    for m in (*range(1,21),24,32,48,64,96,128,256):
        d,r = D**m,(D-1)**m
        h=d-r
        size=(d+r-1)//r
        b=(size-1)*Q_BITS
        lower=fractional_floor(ATG,d,r)
        det=fractional_floor(DET,d,r)
        ok = (Q_BITS+b)*r >= d*ATG[1]
        assert ok and b>=lower and b>=det
        if m<=10:
            opt,kind=sharp(m)
            assert max(lower,det)<=opt<=b
        else:
            opt,kind="","unresolved"
        d_local=energy_cap(d,Q_BITS)
        assert (h<=d//D)==(m==1)
        assert (b<=26)==(m<=10) and (lower>26)==(m>=11)
        data.append(dict(m=m,dimension=d,target_rank=r,rank_loss=h,atg_lower_b=lower,
            conventional_lower_b=det,grouped_b=b,exact_min_b=opt,attainment=kind,
            product_min_b=Q_BITS*((1<<m)-1),max_group=size,strict_local_max_loss=d//D,
            matched_energy_at_26=d_local,raw_bits=Q_BITS*h+4*r,packed_bits=4*d))
    save(out/"ranks.csv",data)
    widths = [dict(b=b, q=Q_BITS, max_m_not_excluded=count_limit(b))
              for b in (0,1,5,8,16,24,25,26,27,32,48,52,64,78,128,256,512,1024)]
    save(out/"cut_limits.csv",widths)
    assert count_limit(26)==10
    # Exclusion at eleven continues to hold even at relative error 1/10.
    loose = F(99,100)*(Q_BITS-log_sqrt_increment(99)[1])/52
    assert loose > F(15,16)**11
    assert F(15,16)**11 < ATG[0]/52 < F(15,16)**10
    return dict(q=Q_BITS, max_at_26=count_limit(26),tests=len(data),
        rank_floor_fraction_at_tenth=format(float(loose),".12f"),
        attained_25=[r["m"] for r in data if r["exact_min_b"]==25],
        attained_26=[r["m"] for r in data if r["exact_min_b"]==26])
