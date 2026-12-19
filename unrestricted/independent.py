"""Independent V14 sign verifier using only stdlib and original trace records."""
import csv
from collections import defaultdict,Counter
from decimal import Decimal as D,localcontext
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
TRACES=BASE/"trace_study"/"results"
V13=BASE/"price_feasibility"/"results"
NAMES="packed g64 g256 two_near two_far memo_near memo_far tile8 tile32 tile64".split()
U=10**6


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def archived():
    catalog={r["id"]:tuple(int(r[f]) for f in ("offset_16","warps","mask"))
             for r in read(TRACES/"catalog.csv")}
    groups=defaultdict(dict)
    for name in ("histograms","swap","new_h7","new_h8","new_h9"):
        for r in read(TRACES/(name+".csv")):
            key=(r.get("panel","swap" if name=="swap" else "new"),r.get("case",r.get("swap")))
            c={catalog[a]:int(b) for a,b in (w.split("x") for w in r["type_counts"].split())}
            groups[key][r["plan"]]=(c,D(r["hardware"])/(U if name=="swap" else 1))
    return groups


@lru_cache(None)
def distance(x,y):
    return D((x[0]-y[0])**2+(x[1]-y[1])**2).sqrt()/16


@lru_cache(None)
def sites(t):
    dx,n,mask=t
    if dx==12:
        return ((0,0),(12,0))
    return ((16-dx,0),)+tuple((16,(16*j+8)//n-8) for j in range(n) if (mask>>j)&1)


@lru_cache(None)
def radial(t,o):
    # Brute force over every possible retained endpoint pair.
    return max(distance(x,o)-distance(y,o) for x in sites(t) for y in sites(t))


def lower(c,o):
    pts=set(x for t in c for x in sites(t))
    far=max(distance(x,o) for x in pts)
    width=D(3) if o!=(0,0) else far+D(max(y for _,y in pts))/16
    return sum(4*n*radial(t,o) for t,n in c.items())-far-width/(1<<28)


def median(v):
    return sum(sorted(v)[4:6])/2


def audit(dest):
    records={(r["panel"],r["case"],r["plan"]):r for r in read(dest/"plans.csv")}
    old={(r["panel"],r["case"],r["plan"]):r for r in read(V13/"candidates.csv")}
    pairs={(r["panel"],r["case"],r["mode"]):r for r in read(dest/"signs.csv")}
    earlier={(r["panel"],r["case"],r["mode"]):r for r in read(V13/"pairs.csv")}
    groups=archived()
    checks=Counter()
    for key,plans in groups.items():
        h,lo,hi,keys=[],[],[],[]
        for name in NAMES:
            c,v=plans[name]
            record=records[key+(name,)]
            previous=old[key+(name,)]
            center=tuple(map(int,record["center16"].split()))
            x=max(D(previous["joint_lo"])/U,lower(c,center))
            # A chosen center suffices for the certificate. It need not be optimal.
            assert 0 <= x*U-D(record["centers"]) < 1
            assert previous["joint_hi"]==record["upper"]
            h.append(v)
            keys.append(c)
            lo.append(D(record["centers"])/U-D("0.0000005"))
            hi.append(D(record["upper"])/U+D("0.0000005"))
        for mode in ("price","mixed"):
            record=pairs[key+(mode,)]
            ref=earlier[key+(mode,)]
            assert record["v13"]==ref["joint"] and record["exact"]==ref["exact"]
            eliminated=set()
            for k,(a,b) in enumerate(combinations(range(10),2)):
                sign=record["centers"][k]
                if sign=="?":
                    continue
                checks[mode]+=1
                if ref["joint"][k]=="?":
                    checks[mode+"_new"]+=1
                assert sign==ref["exact"][k]
                if sign==">":
                    a,b=b,a
                eliminated.add(max(a,b) if sign=="=" else b)
                if sign=="=":
                    assert keys[a]==keys[b] and (mode=="price" or h[a]==h[b])
                elif mode=="price":
                    assert hi[a]<lo[b]
                else:
                    for med in (median(lo),median(hi)):
                        assert h[a]/median(h)+hi[a]/med<h[b]/median(h)+lo[b]/med
            remaining=[name for i,name in enumerate(NAMES) if i not in eliminated]
            assert " ".join(remaining)==record["remaining"]
            checks[mode+"_open_winners"]+=int(len(remaining)>1)
    assert len(groups)==556
    return dict(checks)


def walsh():
    # Two overlapping binary labels with two discarded copies in total.
    # Verify the exact average error identity for all 3^4 possible fibers.
    rows=0
    for a in product((-1,0,1),repeat=4):
        values=[sum(a[2*i+j]*s[i]*t[j] for i,j in product(range(2),repeat=2))
                    for s in product((-1,1),repeat=2) for t in product((-1,1),repeat=2)]
        energy=sum(v*v for v in a)
        assert sum(x*x for x in values)==len(values)*energy
        assert min(x*x for x in values)<=energy
        rows+=1
    return rows


def verify(dest):
    with localcontext() as c:
        c.prec=70
        return dict(walsh=walsh(),**audit(dest))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    print(verify(Path(__file__).resolve().parent/"results"))
