"""Scoped lower bound for two entropy accounting methods, never a lower price bound."""
from fractions import Fraction as F
from math import log2, sqrt
from decimal import Decimal as D, localcontext
from certify import check, logs, lg, table, widths
from barrier import distance_floor
from controls import dec
import verify_numbers as independent

C=86306561209985
N=1<<48
P=(F(C,N),F(N-2*C,N),F(C,N))
S=F(52608368477,10**11)
Y=F(7,16)
DHI=widths(-7,7)[1]
DLO=widths(-7,7)[0]
THRESHOLD=F("1.50095082350")
SCALE=10**14


def ce(x,y,side=0):
    """Outward bounds on binary cross entropy."""
    return x*logs(1/y)[side]+(1-x)*logs(1/(1-y))[side]


def initial():
    c=P[0]
    check(sum(P)==1 and P[1]+2*c==1 and N*c==C and Y==F(7,16))
    check(F(1,2)<S<1 and min(P)>0)
    check(logs(1/c)[0]>THRESHOLD and 1+logs(1/(1-c))[0]>THRESHOLD)
    check(lg(1/(1-c))<F("0.53"))
    # h(r) >= 1.22 h(r/2) on [0,1/2] by concavity with these endpoints.
    k=F("1.22")
    check(k<2 and k*ce(F(1,4),F(1,4),1)<1)
    u=F(2,3)
    length=independent.root((1-u)**2+Y**2)
    check(k>2*(1-u)/length[0])
    # At and above the marker cap the divergence can be zero. Minimize
    # o + 2 h(1/4) distance(o) by the two-dimensional Cauchy inequality.
    b=2*ce(F(1,4),F(1,4))
    limit=ce(S,S)+S*(1+Y*independent.root(b*b-1)[0])/DHI
    check(b>1 and limit>F("1.534")>THRESHOLD)
    # At the farthest relevant hub and r=1/2 the curvature test is strict.
    bmax=independent.root(1+Y**2)[1]/DLO
    check(bmax<2*(1-S))
    gap=1/(2-S)-(u+2*length[1]/3)/DLO
    check(gap>F("0.0026"))
    return gap,limit


def propose(which,o,d):
    # Neither search nor binary64 enters the certificate.
    a,b=float(o/DHI),float(d/DHI)
    c=float(P[0])
    l,h=0.,.5 if which=="subset" else 1.
    if which=="ternary":
        L=1-a-b
        ratio=(float(P[1])/c)**(1/L)
        for _ in range(70):
            x=(l+h)*.5
            if (1+ratio)*(1-x)*((1-x)/(2-x))**(b/L)>x:
                l=x
            else:
                h=x
        z=F(round(l*SCALE),SCALE)
        x=F(round(l*ratio/(1+ratio)*SCALE),SCALE)
        return (1-z,x,z-x)
    s=float(S)
    for _ in range(70):
        x=(l+h)*.5
        derivative=(log2(s*x*(1-c)/((1-s*x)*c))+
                    a*log2((1-x)/x)+b*log2((2-x)/x))
        if derivative<0:
            l=x
        else:
            h=x
    return (F(round(l*SCALE),SCALE),)


def certify(which,o,mid,t):
    a=o/DHI
    b=distance_floor(o,mid)/DHI
    check(0<=a<1 and 0<b<1 and a+b<1)
    if which=="ternary":
        check(min(t)>0 and sum(t)==1)
        z=(1+t[0])/2
        h0,h1=logs(t[0]/z**2)[0],logs(2/z)[0]
        return tuple(logs(1/p)[0]+(1-a-b)*logs(u)[0]+b*h
                     for p,u,h in zip(P,t,(h0,h1,h1),strict=True))
    x=t[0]
    check(0<x<F(1,2) and 0<=o<=F(2,3))
    # Lower tangent of the entire convex function. Negative entropy
    # uses upper cross entropy. Positive entropy uses its lower enclosure.
    def line(r):
        return (ce(S,S)-ce(S*r,S*x,1)+ce(S*r,P[0])+
                S*(a*ce(r,x)+2*b*ce(r/2,x/2)))
    return line(F(0)),line(F(1,2))


def interval(which,left,right):
    mid=(left+right)/2
    row=dict(method=which,left=str(left),right=str(right))
    for key,o in (("L",left),("R",right)):
        t=propose(which,o,distance_floor(o,mid))
        lower=min(certify(which,o,mid,t))
        if lower<THRESHOLD:
            return
        row[key+"_t"]=" ".join(map(str,t))
        row[key+"_lower"]=str(lower)
    return row


def partition(which,left,right,depth=0):
    check(depth<30,"interval proof too deep",which,left,right)
    row=interval(which,left,right)
    if row:
        yield row
    else:
        mid=(left+right)/2
        yield from partition(which,left,mid,depth+1)
        yield from partition(which,mid,right,depth+1)


def crosscheck(rows):
    """Independent decimal formulation at every endpoint of every interval."""
    count=0
    y,s,c=map(dec,(Y,S,P[0]))
    delta=(1+y*y).sqrt()+y
    ln2=D(2).ln()
    log=lambda x:x.ln()/ln2
    def h(t):
        return -t*log(t)-(1-t)*log(1-t)
    for kind,end in (("ternary",F(1)),("subset",F(2,3))):
        last=F(0)
        for r in (x for x in rows if x["method"]==kind):
            lo,hi=F(r["left"]),F(r["right"])
            check(last==lo and lo<hi<=end)
            last=hi
            mid=dec((lo+hi)/2)
            for key,o in (("L",lo),("R",hi)):
                t=tuple(F(v) for v in r[key+"_t"].split())
                low=F(r[key+"_lower"])
                check(low==min(certify(kind,o,(lo+hi)/2,t))>=THRESHOLD)
                a=dec(o)/delta
                b=((1-mid)*(1-dec(o))+y*y)/(((1-mid)**2+y*y).sqrt()*delta)
                if kind=="ternary":
                    v=tuple(map(dec,t))
                    m=((1+v[0])/2,v[1]/2,v[2]/2)
                    values=[log(v[i]/dec(P[i]))-a*log(v[i])-b*log(m[0]*m[i]) for i in range(3)]
                else:
                    x=dec(t[0])
                    value=(h(s)+s*x*log(s*x/c)+(1-s*x)*log((1-s*x)/(1-c))
                           +s*(a*h(x)+2*b*h(x/2)))
                    slope=s*(log(s*x*(1-c)/((1-s*x)*c))+a*log((1-x)/x)+b*log((2-x)/x))
                    values=[value+(u-x)*slope for u in (D(0),D(".5"))]
                check(dec(low)<=min(values)<dec(low)+D("1e-16"))
                count+=len(values)
        check(last==end)
    return count


def run(out):
    curvature,limit=initial()
    a=list(partition("ternary",F(0),F(1)))
    b=list(partition("subset",F(0),F(2,3)))
    table(out/"method_intervals.csv",a+b)
    with localcontext() as ctx:
        ctx.prec=76
        total=crosscheck(a+b)
    return dict(control_counts=[C,N-2*C,C],method_only_lower=str(THRESHOLD),
                ternary_intervals=len(a),subset_intervals=len(b),independent_checks=total,
                curvature_slack_lower=str(curvature),capped_case_lower=str(limit),
                price_counterexample=False)
