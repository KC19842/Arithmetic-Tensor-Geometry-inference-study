"""Independent check of the eight-reader inequalities. No production modules.

Read just three CSV inputs with verify_numbers.py (pinned V18 scripts).
All accept/reject decisions use integers and rational bounds. Decimal only
proposes witnesses for rational powers with large numerator and denominator.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import csv

HERE=Path(__file__).resolve().parent
SPEC=spec_from_file_location("independent_log",HERE/"verify_numbers.py")
N=module_from_spec(SPEC)
SPEC.loader.exec_module(N)
test=N.require
Y=F(7,16)
DELTA=tuple(v+Y for v in N.root(1+Y*Y))
B=F(189,200)


def data(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def direction(hub,primary,ratio):
    # Compute outgoing prices directly with separate normalized priors,
    # including interval bounds in both directions.
    auxiliary=[(1+primary[0])/2]+[x/2 for x in primary[1:]]
    def weights(t):
        raw=auxiliary.copy()
        raw[1]*=t
        return [x/sum(raw) for x in raw]
    left,right=weights(ratio),weights(1/ratio)
    dist=N.root((1-hub)**2+Y*Y)
    def cp(i,swap,side):
        u,v=(right,left) if swap else (left,right)
        return (hub*N.log(1/primary[i])[side]+dist[side]*N.log(1/(u[i]*v[0]))[side])/DELTA[1-side]
    t=[[cp(i,False,1),cp(i,True,1)] for i in range(len(primary))]
    test(t[0][0]==t[0][1]<cp(1,False,0)<cp(1,True,0))
    if len(primary)==3:
        test(t[1][1]<cp(2,False,0) and t[2][0]==t[2][1])
    return t[0][0],(t[1][0]+t[1][1])/2,t[1][0],t[-1][0],cp(0,False,0)


def directional(v,c,e,g):
    h1,h2,x,z,u=map(F,(v["hub3"],v["hub2"],v["x"],v["z"],v["u"]))
    r,s=c["z3"],c["z2"]
    test(r>1 and s>1 and 0<h1<1 and 0<h2<1 and min(x,z,u)>0 and max(x+z,u)<1)
    standard,single,cheap,double,_=direction(h1,[1-x-z,x,z],r)
    for cost,eff in zip((standard,single,cheap,double,double),e[:5],strict=True):
        test(N.log(1/eff)[0]>=cost,"directional",eff)
    base,active,cross,_,base_lo=direction(h2,[1-u,u],s)
    test(g[0]==g[1]==g[2] and 1>g[0]>g[4]>g[3]>0)
    # Prove log2(1+2^base) with a rational distribution for the outside sum.
    t=N.log(1/g[0])[0]
    j,k=0,10**22
    while j+1<k:
        m=(j+k)//2
        if N.log(F(m,10**22-m))[1]<=base:
            j=m
        else:
            k=m
    q=F(j,10**22)
    cost=N.log(1/q)[1]
    outer=max(N.log(1/(1-q))[1],cost+base)
    test(t>=outer and base_lo<=base)
    test(N.log(1/g[3])[0]>=outer+active-base_lo and N.log(1/g[4])[0]>=outer+cross-base_lo)
    test(e[5]==g[5]==0 and 1>e[0]>e[2]>e[1]>e[3]==e[4]>0)
    return str(q)


@lru_cache(None)
def lower(x,p):
    with localcontext() as ctx:
        ctx.prec=65
        n,d=p.numerator,p.denominator
        v=Decimal(x.numerator)/x.denominator
        guess=F(max(0,int((v**(Decimal(n)/d))*10**25)-1),10**25)
    test(guess**d<=x**n<(guess+F(2,10**25))**d)
    return guess


def laws(e,g,c):
    mix=c["mix_skew"]
    H=c["mass_skew"]
    eta=c["slope_skew"]
    mu=c["mu"]
    test(0<mix<1 and eta>0 and mu>0)
    goal=[H+eta*(1+N.EPS-j)+mu*x for j,x in
          ((0,0),(1,0),(1,1),(2,0),(2,F(1,2)),(3,0))]
    # Directly verify the final affine target on every extremal law,
    # including the discarded class, without using the saved slack table.
    for i in range(6):
        test(mix*e[i]+(1-mix)*g[i]>=goal[i])
    for i in range(1,5):
        def mean(v):
            return lower((lower(v[0],1/B)+lower(v[i],1/B))/2,B)
        test(2*(mix*mean(e)+(1-mix)*mean(g))>=goal[0]+goal[i]+mu,i)
    return 10


def combine(v,c):
    K,eta,M,H,mu=(c[k] for k in ("parity_factor_up","slope_original",
        "mass_original","mass_skew","mu"))
    test(c["label_cap"]==B and N.log(K)[0]>=2*Y/DELTA[0])
    test(M==F(v["mass_lower"]) and c["mix_original"]==F(v["mix"]))
    l=c["mix_original"]
    A=[l*F(v["e"+str(j)])+(1-l)*F(v["g"+str(j)]) for j in range(3)]+[F(0)]
    test(eta>0 and min(A[0]-u for u in A[1:])>=eta)
    test(all(u>=M+eta*(1+N.EPS-j) for j,u in enumerate(A)))
    f,h=F(v["g0"]),F(v["g2"])
    test(f>2*h and f==F(v["g1"]))
    # Contradiction at the claimed lower efficiency. A smaller efficiency
    # would force an even larger clean fraction and a smaller error sum.
    r=c["mass_lower"]
    clean=(f-r)/(f-h)-N.EPS
    waste_and_targets=2*(r-M)/eta
    overlap_and_cross=(r-H)/mu
    price=F(1,2)+clean/4-N.EPS/4-(waste_and_targets+overlap_and_cross)/2
    test(r*K<=price and 0<clean<1 and min(waste_and_targets,overlap_and_cross)>0)
    test(8*r*r>1 and N.log(1/r)[1]<=c["loss_up"]<F("1.49982"))
    test(N.margin(c["loss_up"])>0)
    return dict(clean=str(clean),bad_mass=str(waste_and_targets),
                conditional=str(overlap_and_cross),parity_floor=str(price))


def shapes():
    for mask in range(1,256):
        ys=[F(2*j-7,16) for j in range(8) if mask>>j&1]
        if min(ys)==-Y and max(ys)==Y:
            continue
        w=(N.root(1+min(ys)**2)[1]+N.root(1+max(ys)**2)[1]+max(ys)-min(ys))/2
        test(w<=B*DELTA[0])
    test(F(3,4)<B*DELTA[0])
    return 256


def verify(directory):
    v,=[r for r in data(directory/"profiles.csv") if int(r["readers"])==8 and F(r["b"])==1]
    N.inspect(v)
    row,=data(directory/"dual.csv")
    c={k:F(value) for k,value in row.items()}
    raw=data(directory/"directional.csv")
    test([r["row"] for r in raw]==["clean","single","single_cross","double","double_cross","discard"])
    e,g=([F(r[key]) for r in raw] for key in ("ternary","subset"))
    return dict(prior=directional(v,c,e,g),vertices=laws(e,g,c),limit=combine(v,c),
                masks_and_extra=shapes(),loss_up=row["loss_up"],
                positive_units=N.margin(c["loss_up"]))


if __name__=="__main__":
    a=verify(HERE/"results")
    print("Eight-reader upper coefficient",a["loss_up"])
    print("Padded g256 minus g64 margin in integer units",a["positive_units"])
    print("Passed",a["vertices"],"conditional vertices and",a["masks_and_extra"],"geometry checks.")
