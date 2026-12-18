"""Construct single-decoder representatives of the first two V9 changes.

Only exact integer dimensions, label histograms and price intervals are needed.
"""
import csv
import sys
from fractions import Fraction as F
from itertools import product
from math import prod
from limits import ROOT, V, Q, lg, root, save
from independent import certified

sys.path.insert(1,str(ROOT/"trace_study"))
from geometry import evaluate, rounded, LOG15
from decisions import order, blend, blend_intervals
from all_budgets import certified as certify_ranks, ranking
from saved import cases_from, read

SOURCE=ROOT/"trace_study"/"results"
MARKS=(("confirm_large",8,351),("confirm_small",16,3024))


def magnitude(d):
    # ceil(16^d/15^d)
    return (16**d+15**d-1)//15**d


def lower(j):
    # Check the short-precision calculation against an independent one.
    upper=root(V/(1-V))[1]
    coeff=(1-V)*(Q-lg(1+upper)[1])
    k=(coeff*F(16,15)**j-Q).__ceil__()
    value=certified(j)
    assert k<=value and (j>351 or k==value)
    return value


def shifts(parts):
    widths=[magnitude(n) for n in parts]
    return [prod(widths[:i]) for i in range(len(widths))],Q*(prod(widths)-1)


def verify_digits(out):
    # Each block can be shorter than the largest allocated radix.
    data=[]
    for bases in ((2,2),(2,3),(3,2),(3,5),(4,4),(2,3,4),(5,2,3)):
        multiplier=[prod(bases[:i]) for i in range(len(bases))]
        checks=products=0
        for lengths in product(*(range(1,b+1) for b in bases)):
            indices=list(product(*(range(k) for k in lengths)))
            code=[sum(v*s for v,s in zip(word,multiplier)) for word in indices]
            assert len(set(code))==len(indices) and max(code)<prod(bases)
            for a in code:
                neg=[a-z for z in code if z<a]
                assert len(neg)==len(set(neg))
                for b in code:
                    # Decode exactly on the smaller q=5 control.
                    power=5*(b-a)
                    val=F(2)**power
                    assert (val+F(1,2)).__floor__()%32 == int(a==b)
                    products+=1
                maximum=sum(15*F(1,32**n) for n in neg)
                assert maximum<F(1,2)
                checks+=1
        data.append(dict(radices=" ".join(map(str,bases)),tuples=prod(bases),
                         row_bounds=checks,entries=products))
    save(out/"mixed_radix.csv",data)
    return dict(entries=sum(r["entries"] for r in data),row_bounds=sum(r["row_bounds"] for r in data))


def gain(key):
    a,b=evaluate(key)[:2]
    return a[0]-b[1],a[1]-b[0]


def construct(counts,parts):
    n=max(t[1] for t in counts)
    extremal=[(16,n,1),(16,n,1<<(n-1))]
    values=evaluate(extremal[0])
    assert values==evaluate(extremal[1])
    assert values[4]==(0,0)
    for key in counts:
        if key not in extremal:
            assert gain(key)[1]<gain(extremal[0])[0],key
    used=sorted(extremal,key=lambda k:(-counts[k],k))[:len(parts)]
    for k,d in zip(used,parts,strict=True):
        assert counts[k]>=d
    base=tuple(sum(v*evaluate(k)[0][i] for k,v in counts.items()) for i in (0,1))
    # Replace the selected two-terminal factors by explicit grouped
    # representatives. Real rank is 15^d on each support.
    m=sum(parts)
    g=values[0]
    w=values[3]
    lo=base[0]-m*g[1]+(m*w[0]*LOG15[0]).__floor__()
    hi=base[1]-m*g[0]+(m*w[1]*LOG15[1]).__ceil__()
    target=base[0]-m*gain(extremal[0])[1],base[1]-m*gain(extremal[0])[0]
    assert rounded((lo,hi))==rounded(target)
    return (lo,hi),used


def verify_panel(out):
    cases={(r["panel"],r["case"]):p for r,p in cases_from(SOURCE)}
    archived=read(SOURCE/"all_orders.csv")
    data,raw=[],[]
    for panel,idx,threshold in MARKS:
        plans=cases[panel,idx]
        h=[p["hardware"] for p in plans]
        names=[p["name"] for p in plans]
        keys=[tuple(sorted(p["counts"].items())) for p in plans]
        for j in (threshold-1,threshold):
            parts=[j] if threshold==351 else [(j+1)//2,j//2]
            multipliers,b=shifts(parts)
            assert lower(j)<=certified(j,True)<=b
            boxes=[]
            for p in plans:
                interval,used=construct(p["counts"],parts)
                boxes.append(interval)
                cnt=p["counts"]
                raw.append(dict(panel=panel,case=idx,j=j,plan=p["name"],warps=used[0][1],
                    selected_masks=" ".join(str(k[2]) for k in used),
                    available=" ".join(str(cnt[k]) for k in used),take=" ".join(map(str,parts)),
                    base=p["geometry"],price=rounded(interval),hardware=p["hardware"]))
            values=[rounded(z) for z in boxes]
            for mode,v,bound,group in (("pure",values,boxes,keys),
                    ("mixed",blend(h,values),blend_intervals(h,boxes),list(zip(h,keys)))):
                ranks=ranking(v)
                assert certify_ranks(bound,group)==ranks
                original,=[r for r in archived if r["panel"]==panel and int(r["case"])==idx and
                          r["method"]==mode and int(r["start"])<=j<=int(r["stop"])]
                assert tuple(int(k)-1 for k in original["competition_ranks"].split())==ranks
                data.append(dict(panel=panel,case=idx,method=mode,j=j,lower_b=lower(j),
                    tangent_lower=certified(j,True),upper_b=b,gap=b-lower(j),
                    tangent_gap=b-certified(j,True),largest_radix=max(map(magnitude,parts)),
                    multipliers=" ".join(map(str,multipliers)),winner=names[order(v)[0]],
                    reversals=int(original["reversals"]),order=" ".join(names[k] for k in order(v))))
    save(out/"witnesses.csv",data)
    save(out/"witness_plans.csv",raw)
    return [r for r in data if r["method"]=="pure"]


def sweep(out):
    data=[]
    for j in range(11,352):
        lo=lower(j)
        hi=Q*(magnitude(j)-1)
        other=certified(j,True)
        assert lo<=other<=hi
        data.append(dict(j=j,atg_lower=lo,tangent_lower=other,
                         grouped_upper=hi,interval_width=hi-lo))
    save(out/"source_rank.csv",data)
    return [r["j"] for r in data if r["interval_width"]==0]
