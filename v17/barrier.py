"""Uniform obstruction to tuning the two-marker weight formula on the full-width triangle."""
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from math import isqrt
from certify import check,logs,widths,SCALE,table,read,lg,Q

HEIGHT=F(7,16)
ALPHABET=1<<48
C=83774404571465
MASSES=(F(C,ALPHABET),1-2*F(C,ALPHABET),F(C,ALPHABET))
THRESHOLD=F(1509689625,10**9)
S=10**13


def low(x):
    return logs(x)[0]


def dec(q):
    return D(q.numerator)/q.denominator


def empirical_type(o,s):
    """Proposal only. Rounding these trial weights never enters a logarithm without certification."""
    y=dec(HEIGHT)
    delta=(1+y*y).sqrt()+y
    L=1-(dec(o)+dec(s))/delta
    R=dec(s)/delta
    c,d,e=map(dec,MASSES)
    first=(d/c)**(1/L)
    lo,hi=D(0),D(1)
    for j in range(56):
        x=(lo+hi)/2
        t=((1-x)/(2-x))**(R/L)
        if (1+first)*t*(1-x)>x:
            lo=x
        else:
            hi=x
    a=F(round((1-x)*S),S)
    b=F(round(x*first/(1+first)*S),S)
    return a,b,1-a-b


def distance_floor(o,m):
    # Supporting line at midpoint m. The numerator is positive on the unit interval.
    u=(1-m)**2+HEIGHT**2
    den=F(1+isqrt(int(u*SCALE*SCALE)),SCALE)
    return ((1-m)*(1-o)+HEIGHT**2)/den


def lower(o,m,t):
    s=distance_floor(o,m)
    delta=widths(-7,7)[1]
    L=1-(o+s)/delta
    R=s/delta
    check(0<L<1 and R>0 and sum(t)==1 and min(t)>0)
    z=(1+t[0])/2
    # The tangent to 2 h(x/2) - h(x) has these values at 0 and 1.
    endpoints=(low(t[0]/(z*z)),low(2/z),low(2/z))
    return min(low(1/p)+L*low(u)+R*v for p,u,v in zip(MASSES,t,endpoints,strict=True))


def witness(a,b):
    m=(a+b)/2
    record=dict(left=str(a),right=str(b))
    for key,o in (("left",a),("right",b)):
        t=empirical_type(o,distance_floor(o,m))
        exact=lower(o,m,t)
        if exact<THRESHOLD:
            return None
        record[key+"_clean"]=str(t[0])
        record[key+"_one"]=str(t[1])
        record[key+"_floor"]=(exact*10**12).__floor__()
    return record


def cover(a,b,depth=0):
    record=witness(a,b)
    if record:
        yield record
    else:
        check(depth<28,"subdivision did not converge")
        m=(a+b)/2
        yield from cover(a,m,depth+1)
        yield from cover(m,b,depth+1)


def verify_partition(out):
    """Alternate decimal evaluation of every endpoint inequality, with the true tangent line."""
    last=F(0)
    y=dec(HEIGHT)
    delta=(1+y*y).sqrt()+y
    known=read(out/"marker_barrier.csv")
    total=0
    for row in known:
        a,b=F(row["left"]),F(row["right"])
        check(a==last and a<b<=1)
        last=b
        mid=dec((a+b)/2)
        for key,o in (("left",a),("right",b)):
            f=F(row[key+"_clean"])
            g=F(row[key+"_one"])
            typ=f,g,1-f-g
            v=lower(o,(a+b)/2,typ)
            check(int(row[key+"_floor"])==(v*10**12).__floor__() and v>=THRESHOLD)
            # Equivalent cross-entropy tangent, evaluated at the three unit vectors.
            q=tuple(map(dec,typ))
            remote=((1+q[0])/2,q[1]/2,q[2]/2)
            d=((1-mid)*(1-dec(o))+y*y)/((1-mid)**2+y*y).sqrt()
            for j in range(3):
                term=-(dec(o)*q[j].ln()+d*(remote[0]*remote[j]).ln())/delta
                rhs=(term+(q[j]/dec(MASSES[j])).ln())/D(2).ln()
                check(rhs>=dec(THRESHOLD))
                total+=1
    check(last==1)
    return len(known),total


def run(plan,out):
    labels=dict(plan.types)
    check(labels[16,8,129]==12 and labels[16,8,65] and labels[16,8,130])
    c,d,e=MASSES
    check(sum(MASSES)==1 and d+2*e==1)
    check(1+low(1/(c+d))>THRESHOLD and low(1/c)>THRESHOLD and low(3)>THRESHOLD)
    # The same rows can be corrected using information available at an endpoint.
    check(lg(1/(c+d))<F(51,100))
    with localcontext() as ctx:
        ctx.prec=48
        table(out/"marker_barrier.csv",cover(F(0),F(1)))
        ctx.prec=75
        n,k=verify_partition(out)
    return dict(census=[C,ALPHABET-2*C,C],total=ALPHABET,profile_lower=str(THRESHOLD),
                intervals=n,decimal_tangent_checks=k,local_correction_upper="0.51",
                scope="Three-wire entropy estimate for the two markers and full-width cover only")
