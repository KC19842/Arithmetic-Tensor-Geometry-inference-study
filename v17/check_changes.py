"""Decode repeated comparisons and independently bound every newly decided score difference."""
from fractions import Fraction as F
from collections import Counter
from statistics import median
from itertools import combinations
from certify import check,read,table

NAMES="packed g64 g256 two_near two_far memo_near memo_far tile8 tile32 tile64".split()
ROUNDING=F(1,2_000_000)
PAD=F((ROUNDING*(1<<92)).__ceil__())
PAIRS=list(combinations(range(10),2))


def difference(plans,lower,v,i,j):
    # Direct ratio calculation using the admissible interval of the normalizing median.
    low=[F(k)-PAD for k in lower]
    high=[F(q.upper)+PAD for q in plans]
    check(len(plans)==len(lower)==len(v)==10)
    if plans[i].types==plans[j].types:
        check((low[i],high[i])==(low[j],high[j]))
        return (v[i]-v[j],)*2
    u=(v[i]-v[j])/(median(v) or 1)
    z=[u*t for t in (median(low),median(high))]
    return low[i]-high[j]+min(z),high[i]-low[j]+max(z)


def signature(interval):
    a,b=interval
    return "<" if b<0 else ">" if a>0 else "=" if a==b==0 else "?"


def run(src,out,floors,archive,hardware,fresh):
    check([tuple((NAMES[i],NAMES[j])) for i,j in PAIRS]==[
        (u["first"],u["second"]) for u in src.csv("price_feasibility/results/pair_key.csv")])
    zeros=[F(0)]*10
    counts=Counter()
    cases=set()
    inputs=set()
    details={}
    fixed=probe=0
    for cohort,suffix in (("archive",""),("fresh","_signs")):
        for a in read(out/(cohort+"_changes.csv")):
            check(int(a["v17_fixed"])>=int(a["v16_fixed"]))
            if cohort=="archive":
                key=(a["panel"],a["case"])
                label=key[1]
                plans=archive[key]
                v=zeros if a["method"]=="price" else hardware[key]
                check(a["method"] in ("price","mixed"))
                inputs.add(key)
            else:
                key=("fresh",a["group"])
                label=a["cid"]
                plans=fresh[key[1]]
                check(a["method"]=="price")
                v=zeros
                cases.add((key[1],label))
                inputs.add(key)
                check(int(a["v17_outcome"])>=int(a["v16_outcome"]))
                fixed+=int(a["v17_fixed"])>int(a["v16_fixed"])
                probe+=int(a["v17_outcome"])>int(a["v16_outcome"])
            check([c.name for c in plans]==NAMES)
            for (i,j),b,c in zip(PAIRS,a["v16"+suffix],a["v17"+suffix],strict=True):
                if b==c:
                    continue
                check(b=="?" and c in ("<",">"))
                for stage,expected in (("v16",b),("v17",c)):
                    gap=difference(plans,floors[key][stage],v,i,j)
                    check(signature(gap)==expected,(key,stage,i,j,gap))
                check((plans[i].nominal<plans[j].nominal)==(c=="<") if v==zeros else c==a["exact"][PAIRS.index((i,j))])
                item=(*key,a["method"],NAMES[i],NAMES[j],c)
                counts[item]+=1
                if item in details:
                    check(gap==details[item])
                details[item]=gap
    rows=[dict(panel=k[0],case_or_prefix=k[1],method=k[2],left=k[3],right=k[4],relation=k[5],
            records=counts[k],gap_lo_units=str(details[k][0]),gap_hi_units=str(details[k][1]))
          for k in sorted(counts)]
    table(out/"resolved_pairs.csv",rows)
    check(len(counts)==14 and sorted(counts.values())==[1]*8+[20]*6)
    check(len(inputs)==3 and len(cases)==10 and {i[0] for i in cases}=={"141"})
    check(fixed==10 and probe==6)
    return dict(comparisons=sum(counts.values()),distinct_with_policy=len(counts),
             distinct_without_policy=len({(i[0],i[1],i[3],i[4]) for i in counts}),
             inputs=len(inputs),fresh_cases=len(cases),fresh_group=141,
             ordered_lists_locked=fixed,stored_probe_outcomes_locked=probe)
