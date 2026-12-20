"""Paired interval replay. The price tests never read evaluation times."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from statistics import median
from functools import lru_cache
from math import gcd
import gzip
import json
from evidence import index,require,write
from geometry16 import NAMES,IDS,PAD,MICRO,ceil_div
from relay import price

PAIRS=list(combinations(IDS,2))
POLICIES=("price","combined","plus")
ZERO=(0,)*10
METRICS=("first","order","outcome")


def cumulate(c,loss):
    if not c.common:
        return c.v15
    lower=max(c.v15,c.lower-ceil_div(loss.numerator,loss.denominator))
    require(c.v15<=lower<=c.upper,c.name,c.v15,lower,c.upper)
    return lower


def intervals(archive,fresh,stages,out):
    rows=[]
    floors={}
    for panel,case,plans in [*((k,i,p) for (k,i),p in archive.items()),
                             *(("fresh",i,p) for i,p in fresh.items())]:
        low={label:tuple(cumulate(c,loss(c)) for c in plans) for label,loss in stages.items()}
        floors[panel,case]=low
        for i,c in enumerate(plans):
            require(low["v15"][i]==c.v15)
            coefficient,mechanism=price(c)
            row=dict(panel=panel,id=case,plan=c.name,common=int(bool(c.common)),bits=c.bits,
                calculation=mechanism,coefficient=str(coefficient) if c.common else "",
                repeated_label_bits=c.overlap_bits,nominal_lo=c.lower,width_hi=c.width,radius_hi=c.radius,
                detector_width=c.detector if c.common else "",v14_lo=c.v14,upper=c.upper)
            rows.append(dict(row,**{k+"_lo":v[i] for k,v in low.items()}))
    write(out/"intervals.csv",rows)
    return floors,{k:{s:sum(r["panel"] in panels and r[s+"_lo"]>r["v15_lo"] for r in rows)
                      for s in stages} for k,panels in (("archive",{a for a,_ in archive}),("fresh",{"fresh"}))}


def mid2(a):
    t=sorted(a)
    return t[4]+t[5]


def integers(values):
    """Eliminate denominators without rounding or changing any score ratios."""
    d=1
    for v in values:
        d=d*v.denominator//gcd(d,v.denominator)
    xs=tuple(v.numerator*(d//v.denominator) for v in values)
    require(min(xs)>0)
    return xs


def order_indices(plans,values):
    price=[t.nominal for t in plans]
    m=mid2(price)
    h=mid2(values) or 1
    scores=[p*h+u*m for p,u in zip(price,values,strict=True)]
    return sorted(IDS,key=scores.__getitem__),scores


def cmp(a,b):
    return "<" if a<b else ">" if a>b else "="


def signs(plans,low,values):
    lo=[v-PAD for v in low]
    hi=[t.upper+PAD for t in plans]
    x,y=mid2(lo),mid2(hi)
    h=mid2(values) or 1
    require(0<x<=y and h>0)
    def pair(i,j):
        v=values[i]-values[j]
        if plans[i].types==plans[j].types:
            require((lo[i],hi[i])==(lo[j],hi[j]))
            return cmp(v,0)
        if (hi[i]-lo[j])*h+v*(x if v<0 else y)<0:
            return "<"
        if (lo[i]-hi[j])*h+v*(x if v>0 else y)>0:
            return ">"
        return "?"
    return "".join(pair(i,j) for i,j in PAIRS)


@lru_cache(None)
def precedes(s):
    before=[set() for _ in IDS]
    after=[set() for _ in IDS]
    for (i,j),flag in zip(PAIRS,s,strict=True):
        if flag=="?":
            continue
        if flag==">":
            i,j=j,i
        before[j].add(i)
        after[i].add(j)
    return before,after


def review(s,order,chosen,times):
    before,after=precedes(s)
    k=0
    for i in order:
        if len(after[i])!=9-k:
            break
        k+=1
    if len(order)==1 or k==len(order):
        return k,int(k==len(order))
    possible=[i for i in IDS if len(before[i])<3]
    locked=len(after[chosen])>=7 and all(
        i==chosen or times[chosen]<times[i] or times[chosen]==times[i] and i in after[chosen]
        for i in possible)
    return k,int(locked)


def locked_prefix(s,sequence):
    after=precedes(s)[1]
    return next((k for k,i in enumerate(sequence) if len(after[i])!=9-k),len(sequence))


def replay_archive(src,archive,hardware,floors,out):
    key=src.csv("price_feasibility/results/pair_key.csv")
    require(PAIRS==[(NAMES.index(r["first"]),NAMES.index(r["second"])) for r in key])
    write(out/"pair_key.csv",key)
    old=index(src.result("traces/decisions"),"panel","case","mode")
    plans_out=[]
    summary=[]
    changes=[]
    for (panel,i),plans in archive.items():
        for method,values in (("price",ZERO),("mixed",integers(hardware[panel,i]))):
            expected=old[panel,i,method]
            seq,scores=order_indices(plans,values)
            raw="".join(cmp(scores[u],scores[v]) for u,v in PAIRS)
            require(raw==expected["exact"],panel,i,raw,expected["exact"])
            row=dict(panel=panel,case=i,method=method,nominal3=" ".join(NAMES[j] for j in seq[:3]),exact=raw)
            for label,low in floors[panel,i].items():
                s=signs(plans,low,values)
                if label=="v15":
                    require(s==expected["v15"])
                require(all(a=="?" or a==b for a,b in zip(expected["v15"],s,strict=True)))
                row[label]=s
                row[label+"_fixed"]=locked_prefix(s,seq[:3])
                row[label+"_reverse"]=sum(b!="?" and a!=b for a,b in zip(raw,s,strict=True))
                # Archived winners were already certified, independent of device medians.
                require(row[label+"_fixed"]>=1 and expected["winner"]==NAMES[seq[0]])
                for (u,v),a,b in zip(PAIRS,expected["v15"],s,strict=True):
                    if a!=b:
                        changes.append(dict(panel=panel,case=i,method=method,stage=label,
                                            left=NAMES[u],right=NAMES[v],v15=a,sign=b))
            plans_out.append(row)
    require(len(plans_out)==len(old)==1112)
    write(out/"archive.csv",plans_out)
    write(out/"archive_changes.csv",changes,"panel case method stage left right v15 sign".split())
    for method in ("price","mixed"):
        rows=[r for r in plans_out if r["method"]==method]
        for label in low_labels(floors):
            summary.append(dict(method=method,stage=label,inputs=len(rows),pairs=len(rows)*len(PAIRS),
                 open_pairs=sum(r[label].count("?") for r in rows),reversals=sum(r[label+"_reverse"] for r in rows),
                 first=sum(r[label+"_fixed"]>=1 for r in rows),ordered3=sum(r[label+"_fixed"]==3 for r in rows),
                 changed_winners=0))
    write(out/"archive_summary.csv",summary)
    return summary


def low_labels(floors):
    return list(next(iter(floors.values())))


def medians(blocks,stage):
    observations={k:[] for k in NAMES}
    for tag,_,order,us in blocks:
        if tag!=stage:
            continue
        for k,t in zip(order,us,strict=True):
            if k in observations:
                observations[k].append(t)
    require({len(v) for v in observations.values()}=={5 if stage=="select" else 15})
    return tuple(median(observations[k]) for k in NAMES)


def primary(case):
    return int(case["h"]==8 and case["kind"]!="uniform" and case["arm"]!="nested")


def fitted(case,b,model):
    require(model["best"][str(b)] in ("period","hn"))
    k=f"{case['h']}/{case['n']}"
    if model["best"][str(b)]=="period":
        k+=f"/{case['period']}"
    return integers([F(model["cost"][k][x]) for x in NAMES])


def raw_group(src,g):
    return json.loads(gzip.decompress(src.read(f"v15/raw/confirm/group_{g}.json.gz")))


def replay_fresh(src,fresh,floors,out):
    expected=index(src.result("fresh/lists"),"cid","probes","method")
    model=json.loads(src.read("v15/raw/confirm/model.json"))
    details=[]
    probe_rows=[]
    sha=set()
    stages=low_labels(floors)
    for g,plans in sorted(fresh.items(),key=lambda x:int(x[0])):
        seen=set()
        cache={}
        items=raw_group(src,g)
        signature={(r["case"]["prefix_sha"],r["case"]["seed"],r["case"]["h"],r["case"]["kind"])
                   for r in items}
        require(len(signature)==1)
        prefix,seed,depth,kind=signature.pop()
        require(prefix not in sha)
        sha.add(prefix)
        for item in sorted(items,key=lambda r:r["case"]["cid"]):
            c=item["case"]
            require(int(g)==c["group"] and (c["arm"],c["n"]) not in seen)
            seen.add((c["arm"],c["n"]))
            feat=item["features"]
            require([x["plan"] for x in feat]==NAMES and
                    all(F(str(x["geometry"]))*MICRO==p.nominal and x["geometry"]==x["arithmetic"]
                        for x,p in zip(feat,plans,strict=True)))
            hw=integers([F(str(r["hardware"])) for r in feat])
            if g=="354":
                require(hw[1]==hw[2])
            probe=medians(item["blocks"],"select")
            probe_rows.append(dict(cid=c["cid"],group=g,**dict(zip(NAMES,probe,strict=True))))
            decisions=index(item["decisions"],"probes","method")
            for b in (0,3):
                for method,values in zip(POLICIES,(ZERO,hw,fitted(c,b,model)),strict=True):
                    r=decisions[b,method]
                    ref=expected[str(c["cid"]),str(b),method]
                    if values not in cache:
                        seq,_=order_indices(plans,values)
                        tests={label:signs(plans,low,values) for label,low in floors["fresh",g].items()}
                        cache[values]=seq,tests
                    seq,tests=cache[values]
                    order=seq[:b or 1]
                    chosen=min(order,key=probe.__getitem__)
                    require(r["shortlist"]==ref["order"]==" ".join(NAMES[k] for k in order)
                            and r["chosen"]==ref["chosen"]==NAMES[chosen]
                            and int(ref["primary"])==primary(c) and ref["group"]==g,c["cid"],method,b)
                    row=dict(cid=c["cid"],group=g,seed=seed,depth=depth,kind=kind,arm=c["arm"],
                             n=c["n"],primary=primary(c),probes=b,method=method,nominal=r["shortlist"],
                             selected=NAMES[chosen])
                    for label in stages:
                        z=tests[label]
                        k,ok=review(z,order,chosen,probe)
                        old=(int(ref["v15_fixed"]),int(ref["v15_outcome"]))
                        require((k,ok)==old if label=="v15" else k>=old[0] and ok>=old[1],row,label,k,ok,old)
                        require(all(a=="?" or a==x for a,x in zip(tests["v15"],z,strict=True)))
                        row[label+"_fixed"]=k
                        row[label+"_outcome"]=ok
                        row[label+"_signs"]=z
                    details.append(row)
        arms=("both",) if kind=="repeat256" else ("tiled","nested")
        require(seen=={(a,1<<b) for a in arms for b in range(13,18)})
    require(len(sha)==288 and len(details)==len(expected)==14400 and len(probe_rows)==2400)
    write(out/"selection_medians.csv",probe_rows)
    write(out/"fresh.csv",details)
    return summarize(details,stages,out)


def summarize(details,stages,out):
    flags=defaultdict(list)
    for r in details:
        for cohort in (("all","primary") if r["primary"] else ("all",)):
            for stage in stages:
                k=r[stage+"_fixed"]
                flags[cohort,r["probes"],r["method"],stage,r["group"]].append(
                    (k>=1,k==(r["probes"] or 1),bool(r[stage+"_outcome"])))
    groups=[]
    cases=defaultdict(list)
    for (cohort,b,m,s,g),v in flags.items():
        row=dict(cohort=cohort,probes=b,method=m,stage=s,group=g,cases=len(v))
        for metric,col in zip(METRICS,zip(*v),strict=True):
            row[metric]=int(all(col))
            row[metric+"_cases"]=sum(col)
        groups.append(row)
        cases[cohort,b,m,s].append(row)
    result=[]
    for (cohort,b,m,s),records in cases.items():
        row=dict(cohort=cohort,probes=b,method=m,stage=s,groups=len(records),cases=sum(r["cases"] for r in records))
        require((row["groups"],row["cases"])==((288,2400) if cohort=="all" else (64,320)))
        for metric in METRICS:
            for f in (metric,metric+"_cases"):
                row[f]=sum(r[f] for r in records)
        result.append(row)
    diff=[]
    for r in details:
        for s in stages[1:]:
            if any(r[s+"_"+f]!=r["v15_"+f] for f in ("fixed","outcome")):
                diff.append(dict(cid=r["cid"],group=r["group"],method=r["method"],probes=r["probes"],
                    stage=s,nominal=r["nominal"],selected=r["selected"],before_k=r["v15_fixed"],
                    after_k=r[s+"_fixed"],before_outcome=r["v15_outcome"],after_outcome=r[s+"_outcome"]))
    write(out/"fresh_changes.csv",diff,
          "cid group method probes stage nominal selected before_k after_k before_outcome after_outcome".split())
    write(out/"fresh_by_group.csv",groups)
    write(out/"fresh_summary.csv",result)
    return result
