"""Frozen V15 selection data, V16 score convention, V17 floors and V18 replay."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import bounds
import crossing
import compare
import replay as baseline
from certify import ROOT, check, read, table, ceil, upper_ratio
from geometry16 import NAMES, PAD, A, S
from retrospective import price_sensitivity
from check_changes import difference, signature
from split import shape
from verify_numbers import margin

V17=ROOT/"results"


@lru_cache(None)
def rate(n,types):
    _,lo,hi,extra=shape(n,types)
    cap=upper_ratio(lo,hi,8-8//n)
    row=bounds.best(n,cap)
    check(F(row["b"])>=cap)
    base=F(row["loss_up"])
    if n==8:
        crossing.applies(types)
        better=F(crossing.proof()[0]["loss_up"])
        if better<base:
            return base,better,"directional",extra
    return base,base,row["b"],extra


def evaluate(c):
    _,_,old,method,extra=baseline.evaluate(c)
    if c.common!=(A,):
        return old,old,old,"prior",0
    subset,bound,b,spare=rate(c.n,c.types)
    check(extra==spare)
    return old,min(old,subset),min(old,bound),b if bound<old else "prior",extra


def panels(archive,fresh,out):
    index={(r["panel"],r["id"],r["plan"]):r for r in read(V17/"changed_intervals.csv")}
    prior={(r["panel"],r["id"],r["plan"]):r for r in baseline.records("intervals")}
    check(len(index)==5941 and len(prior)==8440)
    changes=[]
    groups=defaultdict(Counter)
    floors={}
    for panel,k,plans in [*((p,i,v) for (p,i),v in archive.items()),*(("fresh",i,v) for i,v in fresh.items())]:
        row={key:[] for key in ("v15","v17","subset","v18")}
        for c in plans:
            key=panel,k,c.name
            v16=prior.pop(key)
            old,middle,new,cap,extra=evaluate(c)
            pre=compare.cumulate(c,old*c.width)
            interim=compare.cumulate(c,middle*c.width)
            post=compare.cumulate(c,new*c.width)
            saved=index.pop(key,None)
            check(pre==int(saved["lower_v17"] if saved else v16["v16_lo"]))
            check(c.upper==int(v16["upper"]) and c.v15<=pre<=interim<=post<=c.upper)
            check(post==(max(c.v15,c.lower-ceil(new*c.width)) if c.common else c.v15))
            for name,x in zip(row,(c.v15,pre,interim,post),strict=True):
                row[name].append(x)
            group=groups["fresh" if panel=="fresh" else "archive",c.n,cap,extra]
            group["plans"]+=1
            group["tightened"]+=int(post>pre)
            group["directional_gain"]+=int(post>interim)
            group["common"]+=int(bool(c.common))
            group["only_common_A"]+=int(c.common==(A,))
            group["old_at_most_1_5"]+=int(bool(c.common) and old<=F(3,2))
            group["new_at_most_1_5"]+=int(bool(c.common) and new<=F(3,2))
            if post>pre:
                changes.append(dict(panel=panel,id=k,plan=c.name,profile=cap,rate=str(new),
                                    lower_v17=pre,lower_subset=interim,lower_v18=post,upper=c.upper))
        floors[panel,k]={name:tuple(x) for name,x in row.items()}
    check(not index and not prior)
    table(out/"interval_changes.csv",changes)
    table(out/"coverage.csv",[dict(cohort=i,readers=j,profile=b,extra=x,**g)
                              for (i,j,b,x),g in sorted(groups.items())])
    result=sum(groups.values(),Counter())
    check(result["plans"]==8440 and result["old_at_most_1_5"]==512)
    check(result["only_common_A"]==5999 and result["tightened"]==5935)
    check(result["new_at_most_1_5"]==1368 and result["directional_gain"]==856)
    return floors,dict(result)


def pair_checks(src,archive,hw,fresh,floors,work,out):
    # Re-derive the hardware and fitted terms only for newly resolved pairs.
    raw={}
    fitted=json.loads(src.read("v15/raw/confirm/model.json"))
    tally=Counter(archive_new=0,fresh_new=0,subset_new=0,directional_new=0)
    changes=[]
    comparisons=defaultdict(list)
    for kind,suffix in (("archive",""),("fresh","_signs")):
        for r in read(work/(kind+".csv")):
            pre=r["v17"+suffix]
            interim=r["subset"+suffix]
            post=r["v18"+suffix]
            check(len(pre)==len(interim)==len(post)==45)
            for left,right in ((pre,interim),(interim,post)):
                check(all(x=="?" or x==y for x,y in zip(left,right,strict=True)))
            tally["subset_new"]+=pre.count("?")-interim.count("?")
            tally["directional_new"]+=interim.count("?")-post.count("?")
            tally[kind+"_records"]+=1
            tally[kind+"_comparisons"]+=len(pre)
            check(int(r["v18_fixed"])>=int(r["v17_fixed"]))
            if kind=="fresh":
                check(int(r["v18_outcome"])>=int(r["v17_outcome"]))
            if pre==post:
                continue
            method=r["method"]
            if kind=="archive":
                key=r["panel"],r["case"]
                cid,probes=r["case"],""
                plans=archive[key]
                v=hw[key] if method=="mixed" else (F(0),)*10
            else:
                key="fresh",r["group"]
                cid,probes=r["cid"],r["probes"]
                plans=fresh[key[1]]
                if key[1] not in raw:
                    raw[key[1]]={str(x["case"]["cid"]):x for x in compare.raw_group(src,key[1])}
                val=raw[key[1]][cid]
                if method=="price":
                    v=(F(0),)*10
                elif method=="combined":
                    v=[F(str(x["hardware"])) for x in val["features"]]
                else:
                    check(method=="plus")
                    v=tuple(map(F,compare.fitted(val["case"],int(probes),fitted)))
            check([p.name for p in plans]==NAMES)
            for (i,j),a,b in zip(compare.PAIRS,pre,post,strict=True):
                if a==b:
                    continue
                check(a=="?" and b in ("<",">"))
                for stage,sign in (("v17",a),("v18",b)):
                    gap=difference(plans,floors[key][stage],v,i,j)
                    check(signature(gap)==sign,stage,key,cid,method,i,j,gap)
                comparisons[key[0],key[1],method,NAMES[i],NAMES[j],b].append(gap)
                changes.append(dict(panel=key[0],prefix_or_input=key[1],case=cid,probes=probes,
                                    policy=method,left=NAMES[i],right=NAMES[j],sign=b,
                                    lower=str(gap[0]),upper=str(gap[1])))
                tally[kind+"_new"]+=1
    check(tally["archive_comparisons"]==50040 and tally["fresh_comparisons"]==648000)
    table(out/"new_comparisons.csv",changes)
    table(out/"new_pairs.csv",[dict(panel=a,prefix_or_input=b,policy=c,left=d,right=e,sign=f,
          records=len(v),min_gap=str(min(i[0] for i in v)),max_gap=str(max(i[1] for i in v)))
          for (a,b,c,d,e,f),v in sorted(comparisons.items())])
    tally["unique_input_pairs"]=len({(a,b,d,e) for a,b,c,d,e,f in comparisons})
    tally["unique_by_policy"]=len({(a,b,c,d,e) for a,b,c,d,e,f in comparisons})
    return dict(tally)


def run(src,archive,hardware,fresh,out):
    floors,coverage=panels(archive,fresh,out)
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        compare.replay_archive(src,archive,hardware,floors,work)
        compare.replay_fresh(src,fresh,floors,work)
        for name in ("fresh_summary","archive_summary"):
            data=[r for r in read(work/(name+".csv")) if r["stage"]!="v15"]
            old=[r for r in read(V17/(name+".csv")) if r["stage"]=="v17"]
            check(old==[r for r in data if r["stage"]=="v17"],name)
            table(out/(name+".csv"),data)
        changes=pair_checks(src,archive,hardware,fresh,floors,work,out)
        rows=read(work/"fresh_by_group.csv")
        issues=[r for r in rows if r["cohort"]=="all" and r["stage"] in ("v17","v18") and
                any(r[m]=="0" for m in ("first","order","outcome"))]
        table(out/"remaining.csv",issues)
        check(not any(r["stage"]=="v18" and r["first"]=="0" for r in issues))
        table(out/"group354.csv",[r for r in rows if r["group"]=="354" and r["cohort"]=="all"])
        check((work/"selection_medians.csv").read_bytes()==(ROOT.parent/"v16/results/selection_medians.csv").read_bytes())
    g=fresh["354"]
    old,middle,new,_,_=evaluate(g[2])
    sensitivity=price_sensitivity(fresh,{"v17":lambda c:old*c.width,"subset":lambda c:middle*c.width,
             "three_halves":lambda c:F(3,2)*c.width,"v18":lambda c:new*c.width},out)
    value=sensitivity["margins"][-1]
    check(value["gap_units"]==margin(new)>0 and value["strict"])
    check(g[1].name=="g64" and g[2].name=="g256" and
          value["used_lo_units"]==floors["fresh","354"]["v18"][2])
    check(all(v>g[1].upper+2*PAD for j,v in enumerate(floors["fresh","354"]["v18"]) if j!=1))
    check(S==1<<92 and old==F("1.509689625389694"))
    check(old>middle>F(3,2)>new and changes["subset_new"]==40 and changes["directional_new"]==0)
    check(changes["archive_new"]==0 and changes["unique_input_pairs"]==1)
    # Only after all comparisons, inspect the older evaluation blocks.
    earlier={r["cid"]:r for r in read(ROOT.parent/"v16/results/group354.csv")}
    wins=0
    for item in compare.raw_group(src,"354"):
        row=earlier.pop(str(item["case"]["cid"]))
        times=compare.medians(item["blocks"],"eval")
        check(all(F(str(times[i]))==F(row[k]) for i,k in ((1,"g64_us"),(2,"g256_us"))))
        check(int(row["faster256"])==int(times[2]<times[1]))
        wins+=int(times[2]<times[1])
    check(not earlier and wins==9)
    return dict(coverage=coverage,pairs=changes,sensitivity=sensitivity,first_choice="g64",
                historical_g256_faster=wins,historical_cases=10)
