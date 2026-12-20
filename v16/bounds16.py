"""Rational certificates. The only logarithm in price calculations has a series enclosure."""
from fractions import Fraction as F
from functools import lru_cache
from geometry16 import S,width
from evidence import require,write
from residuals import EPS,FLOOR
from rank16 import DELTA

LIMIT=F(3,2)
V15=F(317,200)


def ln_interval(x,n=80):
    require(1<=x<=4)
    z=(x-1)/(x+1)
    left=2*sum((z**(2*k+1)/(2*k+1) for k in range(n)),F())
    return left,left+2*z**(2*n+1)/((2*n+1)*(1-z**2))


@lru_cache(None)
def log2_enclose(x,digits=18):
    x=F(x)
    require(1<=x<=4)
    a,b=ln_interval(x)
    c,d=ln_interval(F(2))
    t=10**digits
    lo,hi=F((a*t)//d,t),F((b*t/c).__ceil__(),t)
    require(lo<=a/d<=b/c<=hi and hi-lo<=F(2,t))
    return lo,hi


def up(x):
    return log2_enclose(F(x))[1]


UNCONDITIONAL=up(1/FLOOR)
RANK=up(2/(1-DELTA))


def proven(c):
    from relay import price
    return c.width*price(c)[0]


def comparison_stages():
    return {"v15":lambda c:V15*c.width,"polynomial":lambda c:UNCONDITIONAL*c.width,"v16":proven,
            "if_three_halves":lambda c:min(proven(c),LIMIT*c.width)}


def certificates(out):
    # Split at p0=29/100. For p0 smaller the CDF1 efficiency suffices.
    p=F(29,100)
    safe=(1-p-EPS)/2
    require(safe**2*8>1)
    q=F(9,100)
    parity=F(1,2)+p/4-EPS/4-q/2
    cap=F(71,100)
    rank=(cap-DELTA)/2
    require(rank**2*8>1)
    rows=[]
    # Upper-bound every direct histogram, and the cases with the staging point
    # as common reader, using the entire span of remote consumers.
    for n in (2,4,8):
        h=8-8//n
        lo,hi=width(16,-h,h)
        span=S*h//8
        t=F(span,lo)
        r=up(1/parity)+t
        require(r<LIMIT)
        # A sharper certificate if every off-target residual is inconsistent:
        # split at p0=1/4, using the same two alternatives.
        pure=F(1,2)+F(1,16)-EPS/4
        pure_max=max(up(2/(F(3,4)-EPS)),up(1/pure)+t)
        require(pure_max<LIMIT)
        rows.append(dict(warps=n,width_down_units=lo,width_up_units=hi,span_units=span,
                         detector_ratio_up=str(t),small_p0_loss_up=str(up(1/safe)),
                         parity_loss_up=str(r),unmixed_loss_up=str(pure_max)))
    write(out/"conditional.csv",rows)
    coeffs=[("V15",V15,V15),("L1_L2",*log2_enclose(3/(1-EPS))),
            ("L1_L2_L3",*log2_enclose(1/FLOOR)),("consistent",*log2_enclose(2/(1-DELTA))),
            ("eligible_71_percent",*log2_enclose(1/rank)),("target",LIMIT,LIMIT)]
    require(1< RANK<LIMIT<UNCONDITIONAL<V15)
    write(out/"coefficients.csv",[dict(case=k,lower=str(a),upper=str(b),
          lower_atto=(a*10**18).__floor__(),upper_atto=(b*10**18).__ceil__()) for k,a,b in coeffs])
    return dict(efficiency=str(FLOOR),loss_lower=str(log2_enclose(1/FLOOR)[0]),
                loss_upper=str(UNCONDITIONAL),consistent_loss_upper=str(RANK),
                rank_threshold=str(cap),parity_threshold=str(q))
