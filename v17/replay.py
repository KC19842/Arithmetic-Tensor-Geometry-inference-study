"""Paired comparisons using V16 data. Every published decision is checked against its old record."""
import csv
from collections import Counter
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from certify import check,PRIOR,table,read,print_up,LIMIT,ceil
from split import shape,certificate
from markers import best
import compare
import check_changes
from geometry16 import A
from relay import price as v16price
from retrospective import price_sensitivity


def records(name):
    f=PRIOR/"results"/(name+".csv")
    if f.exists():
        return read(f)
    with ZipFile(str(f)+".zip") as z:
        check(z.namelist()==[f.name])
        return list(csv.DictReader(StringIO(z.read(f.name).decode("utf8"))))


def evaluate(c):
    old,method=v16price(c)
    if not c.common:
        return old,method,old,method,0
    if c.common!=(A,):
        check(method!="relay_dichotomy")
        return old,method,old,method,0
    k=shape(c.n,c.types)
    profile=certificate(*k)
    fresh=F(profile["loss_up"])
    marker=F(best(c.n,F(profile["b_up"]))["loss_up"])
    # Do not depend on the V16 relay proof where the extra point is off the line.
    if k[-1] and method=="relay_dichotomy":
        check(fresh<old,"extra reader must be covered independently")
    if marker<min(fresh,old):
        return old,method,marker,"markers",k[-1]
    if fresh<old:
        return old,method,fresh,"split",k[-1]
    return old,method,old,method,k[-1]


def intervals(archive,fresh,out):
    old_rows={(r["panel"],r["id"],r["plan"]):r for r in records("intervals")}
    check(len(old_rows)==8440)
    results={}
    delta=[]
    totals=Counter()
    repairs=[]
    for panel,i,plans in [*((p,i,v) for (p,i),v in archive.items()),
                           *(("fresh",g,v) for g,v in fresh.items())]:
        stage={"v15":[],"v16":[],"v17":[]}
        for c in plans:
            prev=old_rows.pop((panel,i,c.name))
            old,why,new,how,extra=evaluate(c)
            before=compare.cumulate(c,old*c.width)
            after=compare.cumulate(c,new*c.width)
            check(before==int(prev["v16_lo"]) and (not c.common or old==F(prev["coefficient"])))
            check(why==prev["calculation"] and c.v15<=before<=after<=c.upper)
            check(after==max(c.v15,c.lower-ceil(new*c.width)) if c.common else after==c.v15)
            for label,val in zip(stage,(c.v15,before,after),strict=True):
                stage[label].append(val)
            cohort="fresh" if panel=="fresh" else "archive"
            key=cohort,c.n,extra,why,how
            totals[key,"plans"]+=1
            totals[key,"tighter"]+=int(after>before)
            totals[key,"at_most_1_5"]+=int(c.common!=() and new<=LIMIT)
            totals[key,"new_1_5"]+=int(c.common!=() and new<=LIMIT<old)
            row=dict(panel=panel,id=i,plan=c.name,readers=c.n,extra=extra,v16_method=why,
                     v17_method=how,old_coefficient=print_up(old),new_coefficient=print_up(new),
                     lower_v16=before,lower_v17=after,upper=c.upper)
            if after>before:
                delta.append(row)
            if extra:
                repairs.append(row)
        results[panel,i]={k:tuple(v) for k,v in stage.items()}
    check(not old_rows and len(repairs)==91)
    check(sum(r["v16_method"]=="relay_dichotomy" for r in repairs)==88)
    check(all(r["v17_method"] in ("split","markers") for r in repairs))
    rows=[dict(cohort=k[0],n=k[1],extra=k[2],old=k[3],new=k[4],
               **{f:totals[k,f] for f in ("plans","tighter","at_most_1_5","new_1_5")})
          for k in sorted({q[0] for q in totals})]
    table(out/"applicability.csv",rows)
    table(out/"changed_intervals.csv",delta)
    table(out/"extra_point.csv",repairs)
    return results,{key:sum(r[key] for r in rows) for key in ("plans","tighter","at_most_1_5","new_1_5")}


def compare_records(previous,work,out,sample):
    key=("panel","case","method") if sample=="archive" else ("cid","method","probes")
    old={tuple(r[f] for f in key):r for r in previous}
    sign="" if sample=="archive" else "_signs"
    labels=["_fixed",sign]+(["_outcome"] if sample=="fresh" else ["_reverse"])
    changed=[]
    total=Counter()
    for row in read(work/(sample+".csv")):
        prev=old.pop(tuple(row[f] for f in key))
        check(all(row[f]==prev[f] for f in row if not f.startswith("v17")),row)
        before=row["v16"+sign]
        after=row["v17"+sign]
        check(len(before)==len(after)==45)
        check(all(i=="?" or i==j for i,j in zip(before,after,strict=True)))
        total["rows"]+=1
        total["pair_signs"]+=len(after)
        total["new_signs"]+=sum(i!=j for i,j in zip(before,after,strict=True))
        for f in labels:
            total["changed"+(f or "_signs")]+=int(row["v16"+f]!=row["v17"+f])
        if any(row["v16"+f]!=row["v17"+f] for f in labels):
            changed.append(row)
    check(not old)
    if changed:
        table(out/(sample+"_changes.csv"),changed)
    return dict(total)


def decisions(src,archive,hardware,fresh,out):
    floors,totals=intervals(archive,fresh,out)
    with TemporaryDirectory() as d:
        work=Path(d)
        a=compare.replay_archive(src,archive,hardware,floors,work)
        f=compare.replay_fresh(src,fresh,floors,work)
        changes={k:compare_records(records(k),work,out,k) for k in ("archive","fresh")}
        per=read(work/"fresh_by_group.csv")
        unresolved=[r for r in per if r["stage"]=="v17" and r["cohort"]=="all" and
                    (not int(r["first"]) or not int(r["order"]) or not int(r["outcome"]))]
        table(out/"unresolved.csv",unresolved)
        check({r["group"] for r in unresolved if not int(r["first"])}=={"354"})
        check((work/"selection_medians.csv").read_bytes()==(PRIOR/"results/selection_medians.csv").read_bytes())
        expected=records("fresh_by_group")
        check([r for r in expected if r["stage"]=="v16"]==[r for r in per if r["stage"]=="v16"])
    table(out/"archive_summary.csv",[r for r in a if r["stage"]!="v15"])
    table(out/"fresh_summary.csv",[r for r in f if r["stage"]!="v15"])
    stages={"v16":lambda c:evaluate(c)[0]*c.width,"v17":lambda c:evaluate(c)[2]*c.width,
            "hypothetical_three_halves":lambda c:LIMIT*c.width}
    sense=price_sensitivity(fresh,stages,out)
    c=fresh["354"][2]
    check(floors["fresh","354"]["v17"][2]==int(sense["margins"][1]["used_lo_units"]))
    check(c.name=="g256" and not sense["margins"][1]["strict"])
    pair_review=check_changes.run(src,out,floors,archive,hardware,fresh)
    check(pair_review["comparisons"]==sum(info["new_signs"] for info in changes.values()))
    return dict(coverage=totals,changes=changes,sensitivity=sense,
                pair_review=pair_review,
                group354_upper=print_up(evaluate(c)[2]),full_replay=True,independent_groups=288,
                repaired_relay_rows=88,extra_site_rows=91)
