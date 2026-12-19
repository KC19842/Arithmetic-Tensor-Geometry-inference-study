"""Unrestricted price bounds, using the immutable V13 panel and scoring rules."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT/"price_feasibility"))
import prices13 as prev
from prices13 import UNIT,MICRO,certify,PAIRS,NAMES,save,compare,best,micro,PAD,median2
from geometry import terminal_heights
from io_utils import summary

GLOBAL=(0,0)
SHARED=(12,0)


@lru_cache(None)
def points(t):
    dx,n,mask=t
    if dx==12:
        return GLOBAL,SHARED
    return (GLOBAL if dx==16 else SHARED,)+tuple((16,y) for y in terminal_heights(n,mask))


@lru_cache(None)
def length(x,y):
    a,b=x
    u,v=y
    k=((a-u)**2+(b-v)**2)*(UNIT//16)**2
    r=isqrt(k)
    return r,r+(r*r!=k)


@lru_cache(None)
def radial(t,hub):
    lengths=[length(hub,x) for x in points(t)]
    return max(x[0] for x in lengths)-min(x[1] for x in lengths)


@lru_cache(None)
def anchors(n):
    sites=(GLOBAL,SHARED)+tuple((16,y) for y in terminal_heights(n,(1<<n)-1))
    return sites+tuple((a,y) for a in (1,4,8,10,11,13,14,15)
                        for y in (-3,-1,0,1,3))


def batch(counts,hub):
    return 4*sum(v*max(0,radial(t,hub)) for t,v in counts.items())


def certificates(p):
    z,info=prev.enclose(p)
    counts=p["counts"]
    n=max(t[1] for t in counts)
    unit=info["any_site_cap"]
    star=4*sum(v*radial(t,GLOBAL) for t,v in counts.items() if t[0]!=4)
    # Using all coordinates of the staged labels may require additional transport.
    moved=batch(counts,GLOBAL)
    assert moved>=star
    def cap(o):
        # The new center may lie outside the old hull. Reserve 3 for
        # the width of the containing rectangle and the actual far radius.
        if o==GLOBAL:
            return unit
        return max(length(o,x)[1] for x in anchors(n)[:2+n])+3*(UNIT>>28)
    score,center=max((batch(counts,o)-cap(o),o) for o in anchors(n))
    l,h=z["joint"]
    entropy=prev.atg_excess(0,info["delta_hi"],True)
    rank=info["delta_hi"]+prev.ceil(4*prev.LOST*info["delta_hi"])
    methods={"v13":l,"signed_atg":max(l,star-entropy),
             "signed_rank":max(l,star-rank),"incident":max(l,star-unit),
             "moved_atg":max(l,star-unit,moved-entropy),
             "moved_rank":max(l,star-unit,moved-rank),
             "transport":max(l,moved-unit),"centers":max(l,score)}
    assert list(methods.values())==sorted(methods.values()) and max(methods.values())<=h
    return methods,h,center,z["joint_site"][0]


def million(x):
    return x*MICRO//UNIT


def pair_margins(plans,boxes,mixed):
    # Independent interval for each difference, in price units.
    h=[p["hardware"] for p in plans]
    mh=median2(h)
    ml,mu=(median2([v[j] for v in boxes]) for j in (0,1))
    for i,j in PAIRS:
        a,b=boxes[i]
        c,d=boxes[j]
        diff=h[i]-h[j] if mixed else 0
        yield a-d+min(diff*ml,diff*mu)//mh, b-c-((-max(diff*ml,diff*mu))//mh)


def run(out):
    jobs=certify.cases()
    path=ROOT/"price_feasibility"/"results"
    old={(r["panel"],int(r["case"]),r["mode"]):r for r in certify.read(path/"pairs.csv")}
    rows,candidates,stats=[],[],defaultdict(Counter)
    open_pairs=defaultdict(list)
    stage=Counter()
    for desc,plans in jobs:
        panel,case=desc["panel"],desc["case"]
        cert=[certificates(p) for p in plans]
        for p,(a,u,o,site) in zip(plans,cert):
            candidates.append(dict(panel=panel,case=case,plan=p["name"],
                **{k:million(x) for k,x in a.items() if k in ("v13","incident","transport","centers")},
                upper=-million(-u),one_site=million(site),center16=" ".join(map(str,o))))
        for mixed,mode in ((False,"price"),(True,"mixed")):
            r=old[panel,case,mode]
            base=r["exact"]
            current=r["joint"]
            entry=dict(panel=panel,case=case,mode=mode,exact=base)
            first=[""]*len(PAIRS)
            differences={}
            for k in cert[0][0]:
                boxes=[(a[k],b) for a,b,_,_ in cert]
                s=compare(plans,boxes,mixed)
                differences[k]=list(pair_margins(plans,boxes,mixed))
                if k=="v13":
                    assert s==r["joint"]
                if k in ("v13","incident","transport","centers"):
                    entry[k]=s
                for j,(a,b) in enumerate(zip(current,s)):
                    assert a=="?" or a==b
                    if a=="?" and b!="?":
                        first[j]=k
                counts=stats[mode,k]
                counts.update(pairs=len(s),open_pairs=s.count("?"),resolved=len(s)-s.count("?"),
                    preserved=sum(x==y for x,y in zip(s,base)),
                    changed=sum(x!=y and x!="?" for x,y in zip(s,base)),
                    newly_resolved=current.count("?")-s.count("?"),
                    certified_winners=int(len(best(s))==1),
                    open_winners=int(len(best(s))>1),
                    changed_winners=int(len(best(s))==1 and best(s)!=best(base)))
                current=s
            final=current
            was=best(r["joint"])
            now=best(final)
            target=best(base)
            if len(now)==1:
                status="preserved" if now==target else "reversed"
            else:
                status="improved_lower" if any(m["centers"]>m["v13"] for m,_,_,_ in cert) else "unresolved"
            entry.update(old_winner=target[0],initial=" ".join(was),remaining=" ".join(now),status=status)
            rows.append(entry)
            for j,(i,f) in enumerate(PAIRS):
                if r["joint"][j]!="?":
                    continue
                lo,hi=differences["v13"][j]
                l,h=differences["centers"][j]
                discrepancy=max(cert[z][3]-cert[z][0]["v13"] for z in (i,f))
                # Small distance from a signed interval to resolution first.
                margin=max(0,min(-lo,hi))
                if final[j]!="?":
                    state="preserved" if final[j]==base[j] else "reversed"
                elif h<hi or l>lo:
                    state="improved_lower"
                else:
                    state="unresolved"
                stage[mode,state]+=1
                open_pairs[mode].append(dict(panel=panel,case=case,pair=j+1,
                    previous_gap=million(margin),site_gap=million(discrepancy),
                    lo=million(l),hi=-million(-h),status=state,step=first[j]))
    save(out/"plans.csv",candidates)
    save(out/"signs.csv",rows)
    totals=[dict(mode=a,method=b,**v) for (a,b),v in stats.items()]
    save(out/"coverage.csv",totals)
    for mode,values in open_pairs.items():
        values.sort(key=lambda r:(r["previous_gap"],-r["site_gap"]))
        save(out/(mode+"_open.csv"),values)
    return dict(inputs=len(jobs),plans=len(candidates),methods=totals,
                outcomes={a+"_"+b:c for (a,b),c in stage.items()})
