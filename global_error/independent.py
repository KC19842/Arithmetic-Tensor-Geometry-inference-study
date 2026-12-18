"""Standalone second check. Run directly with standard-library Python.

No imports from the study or NumPy. Uses decimal fixed-point integer geometry,
a convexity bound for the logarithm and explicit comparisons of all plan pairs.
"""
import csv
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"trace_study"/"results"
U = 10**30
DECLARED_POWER = 20535
GROUP_POWER = 290


def read(path):
    with path.open("r",encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def length(x,y):
    # y and x are integer sixteenths.
    return isqrt((x*x+y*y)*(U//16)**2)


@lru_cache(None)
def label(key):
    d,n,mask = key
    if d == 12:
        assert (n,mask) == (1,1)
        return 3*U//4
    assert n in (2,4,8) and d in (4,16) and 0 < mask < (1<<n)
    a = (mask & -mask).bit_length()-1
    b = mask.bit_length()-1
    y = ((2*a+1)-n)*8//n
    z = ((2*b+1)-n)*8//n
    return (length(d,y)+length(d,z)+(z-y)*(U//16))//2


def measurements(counts):
    n = max(row[1] for row in counts)
    assert sum(1 for i in range(n) if any(t[1]==n and t[2]>>i&1 for t in counts)) == n
    assert any(t[0] in (12,16) for t in counts)
    step = U//(2*n)
    delta = isqrt((4*n*n+(n-1)**2)*step**2) + (n-1)*step
    low = 4*sum(label(t)*v for t,v in counts.items())
    high = low + 8*sum(counts.values())
    a = low//(delta+1)
    assert high//delta == a and a > DECLARED_POWER
    # -log2(1-x) <= 2x on [0,1/2] by the chord bound.
    loss = 1 + ((2*(delta+1)) >> (a-DECLARED_POWER))
    # For a repeated group an independent coordinate projection suffices.
    g = max(counts,key=counts.get)
    assert 4*counts[g] > GROUP_POWER
    loss2 = 1 + ((2*(label(g)+2)) >> (4*counts[g]-GROUP_POWER))
    return low,high,a,loss,loss2


def key(r,tag=None):
    return (tag or r["panel"],int(r.get("case",r.get("swap"))),r["plan"])


def sources():
    ids = {int(r["id"]):tuple(map(int,(r["offset_16"],r["warps"],r["mask"])))
           for r in read(SOURCE/"catalog.csv")}
    rows = {}
    for file,tag in [("histograms",None),("new_h7","new"),("new_h8","new"),
                     ("new_h9","new"),("swap","swap")]:
        for r in read(SOURCE/(file+".csv")):
            k = key(r,tag)
            assert k not in rows
            counts = {}
            for word in r["type_counts"].split():
                t,n = map(int,word.split("x"))
                assert ids[t] not in counts
                counts[ids[t]] = n
            rows[k] = counts
    return rows


def midpoint(seq):
    b = sorted(seq)
    return b[4]+b[5]


def compare(intervals, six, counts):
    s = []
    for i,j in combinations(range(10),2):
        a,b = intervals[i],intervals[j]
        if six[i] == six[j]:
            assert counts[i] == counts[j] and a == b
            s.append("=")
        elif six[i] < six[j]:
            assert a[1] < b[0]
            s.append("<")
        else:
            assert a[0] > b[1]
            s.append(">")
    return "".join(s)


def verify(out):
    recorded = {key(r):r for file in ("archived","new","swap")
                for r in read(out/(file+".csv"))}
    reference = {(r["panel"],int(r["case"])):r for r in read(out/"pairs.csv")}
    source = sources()
    jobs = defaultdict(list)
    for file,tag in (("control_archived",None),("control_new","new"),("swap","swap")):
        for row in read(SOURCE/(file+".csv")):
            code = key(row,tag)
            counts = source.pop(code)
            prior = recorded.pop(code)
            lo,hi,a,loss,loss2 = measurements(counts)
            micro,h = int(row["base"]),int(row["hardware"])
            assert a == int(prior["global_floor"]) and micro == int(prior["micro_price"])
            # Strictly interior to the same rounding cell, in both proofs.
            assert (2*micro-1)*U < (lo-max(loss,loss2))*2_000_000
            assert hi*2_000_000 < (2*micro+1)*U
            jobs[code[:2]].append((counts,micro,h,lo-loss,hi,code[2]))
    assert not recorded and not source and len(jobs)==556
    pure_ties = mixed_ties = 0
    for case,group in jobs.items():
        assert len(group)==10
        truth = reference.pop(case)
        counts,v,h,lo,hi,names = zip(*group)
        raw = list(zip(lo,hi))
        pure = compare(raw,v,counts)
        scaled = [(x*midpoint(h)+z*midpoint(lo),y*midpoint(h)+z*midpoint(hi))
                  for x,y,z in zip(lo,hi,h)]
        target = [z*midpoint(v)+p*midpoint(h) for z,p in zip(h,v)]
        mixed = compare(scaled,target,list(zip(counts,h)))
        assert truth["price"] == pure and truth["mixed"] == mixed
        assert truth["price_winner"] == names[v.index(min(v))]
        assert truth["mixed_winner"] == names[target.index(min(target))]
        pure_ties += pure.count("=")
        mixed_ties += mixed.count("=")
    assert not reference
    return dict(plans=10*len(jobs),pairs_per_mode=45*len(jobs),pure_ties=pure_ties,
                mixed_ties=mixed_ties, safe_log2_K=DECLARED_POWER,group_log2_K=GROUP_POWER)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    print(verify(HERE/"results"))
