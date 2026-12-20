"""Independent integer enclosures of all V15 candidates. No use of V14 or V15 code."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from collections import defaultdict
from evidence import require,index

S=1<<92
PAD=(S+1999999)//2000000
MICRO=1000000
NAMES="packed g64 g256 two_near two_far memo_near memo_far tile8 tile32 tile64".split()
IDS=list(range(len(NAMES)))
A=(0,0)
B=(12,0)


def ceil_div(n,d):
    return -((-n)//d)


@lru_cache(None)
def radius(dx,y):
    z=(dx*dx+y*y)*(S*S)
    t=isqrt(z)
    return t,t+int(t*t!=z)


def width(dx,lo,hi):
    a,b=radius(dx,lo),radius(dx,hi)
    return (a[0]+b[0]+(hi-lo)*S)//32,ceil_div(a[1]+b[1]+(hi-lo)*S,32)


@lru_cache(None)
def support(t):
    dx,n,mask=t
    if dx==12:
        require(t==(12,1,1))
        return frozenset((A,B)),(3*S//4,3*S//4),0
    require(dx in (4,16) and n in (2,4,8) and 0<mask<1<<n,t)
    y=[(16*j+8)//n-8 for j in range(n) if (mask>>j)&1]
    span=(y[-1]-y[0])*(S//16)
    return frozenset({A if dx==16 else B,*[(16,t) for t in y]}),width(dx,y[0],y[-1]),span


@dataclass(frozen=True)
class Candidate:
    name:str
    types:tuple
    nominal:int
    lower:int
    upper:int
    common:tuple
    width:int
    radius:int
    detector:int
    bits:int
    overlap_bits:int
    v14:int
    v15:int
    n:int


def reconstruct(name,counts,nominal,old):
    require(len(counts)==len({t for t,_ in counts}) and all(k>0 for _,k in counts))
    lo=hi=attain=bits=overlap=0
    sets=[]
    for t,k in counts:
        points,w,span=support(t)
        bits+=4*k
        overlap+=4*k*int(len(points)>2)
        sets.append(points)
        lo+=4*k*w[0]
        hi+=4*k*w[1]
        if t[0]!=4:
            attain=max(attain,w[0]-span)
    require(round(F(lo*MICRO,S))==nominal==round(F(hi*MICRO,S)),name,nominal)
    common=tuple(sorted(frozenset.intersection(*sets)))
    points=frozenset.union(*sets)
    heights=sorted(y for x,y in points if x==16)
    n=len(heights)
    require(A in points and n in (2,4,8) and heights==[(16*i+8)//n-8 for i in range(n)])
    W=width(16,min(heights),max(heights))[1]
    R=ceil_div(radius(16,max(heights))[1],16)
    prior=max(old,lo-ceil_div(W*317,200)) if common else old
    upper=hi-attain
    require(0<=old<=prior<=upper and 0<attain<=R)
    repeated=[y for group in sets if len(group)>2 for x,y in group if x==16]
    # The source endpoint of a staged fill is outside the line of consumers,
    # but reads no label duplicated among those consumers.
    detector=(max(repeated)-min(repeated))*S//16 if common and repeated else 0
    if common:
        require(all(len(group)<=2 or all(x==16 for x,y in group-set(common)) for group in sets))
        require(bool(detector)==bool(overlap))
    return Candidate(name,counts,nominal,lo,upper,common,W,R,detector,bits,overlap,old,prior,n)


def decode(encoded,catalog):
    return tuple(sorted((catalog[int(i)],int(n)) for i,n in
                        (item.split("x") for item in encoded.split())))


def panels(src):
    trace=lambda f:src.csv("trace_study/results/"+f+".csv")
    cat={int(r["id"]):(int(r["offset_16"]),int(r["warps"]),int(r["mask"])) for r in trace("catalog")}
    types={}
    for file in ("histograms","new_h7","new_h8","new_h9","swap"):
        for r in trace(file):
            k=(r.get("panel","swap" if file=="swap" else "new"),r.get("case",r.get("swap")),r["plan"])
            require(k not in types)
            types[k]=decode(r["type_counts"],cat)
    archive=index(src.result("archive/plans"),"panel","case","plan")
    boxes=index(src.result("traces/plans"),"panel","case","plan")
    require(len(types)==5560 and types.keys()==archive.keys()==boxes.keys())
    plans=defaultdict(dict)
    hardware=defaultdict(dict)
    for key in sorted(types):
        panel,i,name=key
        row=boxes[key]
        units=F(archive[key]["price"])*MICRO
        require(units.denominator==1)
        z=reconstruct(name,types[key],int(units),int(row["v14_lo"]))
        require((z.lower,z.width,z.v15,z.upper,int(bool(z.common)))==tuple(int(row[k]) for k in
               ("nominal_lo","width_hi","v15_lo","feasible_hi","common")),key)
        plans[panel,i][name]=z
        hardware[panel,i][name]=F(archive[key]["hardware"])
    fresh=defaultdict(dict)
    for row in src.result("fresh/histograms"):
        g,name=row["group"],row["plan"]
        z=reconstruct(name,decode(row["types"],cat),int(row["nominal_micro"]),int(row["v14_units"]))
        require(name not in fresh[g] and (z.v15,z.upper,int(bool(z.common)))==
                (int(row["v15_units"]),int(row["upper_units"]),int(row["common"])),g,name)
        fresh[g][name]=z
    require(len(plans)==556 and len(fresh)==288)
    def ordered(t):
        require(set(t)==set(NAMES))
        return [t[name] for name in NAMES]
    return ({k:ordered(v) for k,v in plans.items()},{k:ordered(v) for k,v in hardware.items()},
            {k:ordered(v) for k,v in fresh.items()})
