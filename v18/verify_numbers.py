"""Standalone independent V18 arithmetic verifier. Use Python -B -I -S.

This file checks the six geometric certificates and the group 354 price
comparison. The analytic reduction to these inequalities is in PROOF.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, ceil
from pathlib import Path
import csv

Q=1<<26
EPS=F(1,Q*Q-1)
S=1<<92
GEOMETRY=10**38
TOL=F(1,10**15)


def require(x,*details):
    if not x:
        raise ArithmeticError(details)


@lru_cache(None)
def natural(x):
    # ln x = 2(z + z^3/3 + ...). On [1,2] the omitted tail is geometric.
    require(1<=x<=2)
    z=(x-1)/(x+1)
    n=32
    a=sum(2*z**(2*i+1)/(2*i+1) for i in range(n))
    b=a+2*z**(2*n+1)/((2*n+1)*(1-z*z))
    return a,b


@lru_cache(None)
def log(x):
    x=F(x)
    require(x>0)
    m=0
    while x>=2:
        x/=2
        m+=1
    while x<1:
        x*=2
        m-=1
    a,b=natural(x)
    u,v=natural(F(2))
    # Limit denominator growth before combining many terms.
    scale=10**27
    return F((a*scale)//v,scale)+m, F(ceil(b*scale/u),scale)+m


def root(x):
    j=isqrt(int(x*GEOMETRY**2))
    require(F(j,GEOMETRY)**2<=x<F(j+1,GEOMETRY)**2)
    return F(j,GEOMETRY),F(j+1,GEOMETRY)


def costs(y,o,weights):
    require(0<o<1 and sum(weights)==1 and min(weights)>0)
    delta=root(1+y*y)[0]+y
    dist=root((1-o)**2+y*y)[1]
    aux=[(1+weights[0])/2]+[u/2 for u in weights[1:]]
    # Each nonzero label goes left or right. A zero sends two zero labels.
    return tuple((o*log(1/x)[1]+dist*(log(1/aux[0])[1]+log(1/z)[1]))/delta
                 for x,z in zip(weights,aux,strict=True))


def inspect(r):
    get=lambda k:F(r[k])
    n=int(r["readers"])
    b=get("b")
    require(n in (2,4,8) and 0<b<=1)
    y=F(n-1,2*n)
    x,z,u=get("x"),get("z"),get("u")
    E=tuple(get("e"+str(i)) for i in range(3))
    G=tuple(get("g"+str(i)) for i in range(3))
    require(1>E[0]>E[1]>E[2]>0 and 1>G[0]==G[1]>G[2]>0)
    tri=costs(y,get("hub3"),[1-x-z,x,z])
    for i in range(3):
        require(b*log(1/E[i])[0]>=tri[i],"ternary",n,i)
    c0,c1=costs(y,get("hub2"),[1-u,u])
    require(0<c0<c1)
    # A rational prior for the *outer* choice proves the bound without
    # exponentiating a logarithm. For S mass s, H(s) <= cross-entropy.
    # Choose 1-zeta for the plain option and zeta for the marked option.
    # Balance the two prices, then check the full increment over the
    # larger of them with opposite-sided enclosures for the subtraction.
    target0=b*log(1/G[0])[0]
    target2=b*log(1/G[2])[0]
    scale=10**24
    low,high=0,scale
    while low+1<high:
        mid=(low+high)//2
        if log(F(mid,scale-mid))[1]<=c0:
            low=mid
        else:
            high=mid
    zeta=F(low,scale)
    plain=log(1/(1-zeta))[1]
    base=log(1/zeta)[1]
    o=get("hub2")
    low=(o*log(1/(1-u))[0]+root((1-o)**2+y*y)[0]*log(1/(1-u/2)**2)[0])/(root(1+y*y)[1]+y)
    outer=max(plain,base+c0)
    require(low<=c0 and outer<=target0 and outer+c1-low<=target2,"binary",n,b)
    # Direct solution of the linear relaxation. The row classes have
    # minimum energy costs 0,1,2,3. Each variable carries two payoffs.
    vectors=(E+(F(0),),G+(F(0),))
    p=get("mix")
    require(0<p<1)
    terms=[p*a+(1-p)*b0 for a,b0 in zip(*vectors,strict=True)]
    value=get("mass_lower")
    t=terms[0]-terms[1]
    require(t>0 and all(terms[j]>=value+t*(1+EPS-j) for j in range(4)))
    c=get("clean_switch")
    q=(c,1-2*c-EPS,c+EPS,0)
    require(min(q)>=0 and sum(q)==1 and sum(i*a for i,a in enumerate(q))==1+EPS)
    for v in vectors:
        require(sum(a*x for a,x in zip(q,v,strict=True))==value)
    a0,a1=log(1/value)
    require(get("loss_up")-TOL<b*a0<=b*a1<=get("loss_up"),"rounding",n,b)
    return str(zeta)


def margin(bound):
    lo=499348916351963883453536405794412
    hi=499337521236509293371523088135611
    width=7571318402873222122142898528
    padding=ceil(F(S,2_000_000))
    return lo-hi-2*padding-ceil(bound*width)


def verify(path):
    with open(path,encoding="utf8",newline="") as stream:
        data=list(csv.DictReader(stream))
    results={}
    for r in data:
        k=(int(r["readers"]),F(r["b"]))
        require(k not in results)
        results[k]=dict(loss_up=r["loss_up"],outer_prior=inspect(r))
    require(len(results)==6)
    bound=F(results[8,1]["loss_up"])
    require(bound<F("1.505") and margin(bound)>0>margin(F("1.509689625389694")))
    return results


if __name__=="__main__":
    result=verify(Path(__file__).resolve().parent/"results/profiles.csv")
    for key,v in result.items():
        print("Readers, label cap and loss bound",key[0],str(key[1]),v["loss_up"])
    print("Group 354, g256 minus g64 after padding, integer units",margin(F(result[8,1]["loss_up"])))
