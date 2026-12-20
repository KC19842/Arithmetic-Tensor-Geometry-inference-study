"""Additional checks over exported records, independent of the order/choice functions."""
from collections import Counter,defaultdict
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
import csv
from evidence import require,index,write
from geometry16 import NAMES,S,PAD


def read(out,file):
    with (out/(file+".csv")).open(encoding="utf8",newline="") as fp:
        return list(csv.DictReader(fp))


def verify_geometry(archive,fresh,out):
    intervals=index(read(out,"intervals"),"panel","id","plan")
    require(len(intervals)==8440)
    tally=defaultdict(Counter)
    with localcontext() as ctx:
        ctx.prec=80
        for panel,i,plans in [*((x,i,z) for (x,i),z in archive.items()),
                               *(("fresh",i,z) for i,z in fresh.items())]:
            for p in plans:
                r=intervals[panel,i,p.name]
                w,saving=D(0),D(0)
                for (d,n,m),cnt in p.types:
                    if d==12:
                        price=D(3)/4
                        saving=max(saving,price)
                    else:
                        heights=[(D(j)+D("0.5"))/n-D("0.5") for j in range(n) if m>>j&1]
                        radius=lambda y:((D(d)/16)**2+y*y).sqrt()
                        a,b=heights[0],heights[-1]
                        price=(b-a+radius(a)+radius(b))/2
                        if d==16:
                            saving=max(saving,price-b+a)
                    w+=4*cnt*price
                y=D(1)/2-D(1)/(2*p.n)
                W=(1+y*y).sqrt()+y
                require(0<=w*S-int(r["nominal_lo"])<2*p.bits+1)
                require(0<=D(r["upper"])/S-w+saving+D("1e-70")<D("1e-20"))
                require(0<=D(r["width_hi"])-W*S<2)
                require(int(r["v14_lo"])<=int(r["v15_lo"])<=int(r["polynomial_lo"])<=
                        int(r["v16_lo"])<=int(r["if_three_halves_lo"])<=int(r["upper"]))
                count=tally["fresh" if panel=="fresh" else "archive"]
                count["plans"]+=1
                if r["common"]=="0":
                    require(r["v16_lo"]==r["v15_lo"] and r["coefficient"]=="")
                    continue
                c=F(r["coefficient"])
                loss=F(int(r["width_hi"]))*c
                v=D(c.numerator)/c.denominator
                floor=int(r["nominal_lo"])-loss.__ceil__()
                require(D(floor)/S<=w-W*v and max(floor,int(r["v15_lo"]))==int(r["v16_lo"]))
                count["common"]+=1
                count["le_three_halves"]+=int(2*c<=3)
                count["tightened"]+=int(int(r["v16_lo"])>int(r["v15_lo"]))
                count[r["calculation"]]+=1
                count["better_than_polynomial"]+=int(int(r["v16_lo"])>int(r["polynomial_lo"]))
    write(out/"applicability.csv",[dict(panel=k,**dict(sorted(x.items()))) for k,x in tally.items()])
    return dict(tally)


def summary_checks(src,out):
    # Compare with ALL supplied decision records, including signs away from the leaders.
    choices=index((r for r in src.result("engineering/choices") if r["phase"]=="confirm"),
                  "cid","probes","method")
    feat=src.result("engineering/features")
    require(len(feat)==33000 and all(F(r["geometry"])==F(r["arithmetic"]) for r in feat))
    probes=index(read(out,"selection_medians"),"cid")
    for r in feat:
        if r["phase"]=="confirm":
            require(F(r["select_us"])==F(probes[r["cid"]][r["plan"]]))
    del feat
    all_cases=index((r for r in src.result("engineering/cases") if r["phase"]=="confirm"),"cid")
    records=read(out,"fresh")
    require(len(records)==len(index(records,"cid","method","probes"))==14400)
    pair_key=[(r["first"],r["second"]) for r in read(out,"pair_key")]
    unresolved=[]
    changes=[]
    for sample in ("archive","fresh"):
        data=read(out,"archive") if sample=="archive" else records
        for r in data:
            if sample=="fresh":
                b=r["probes"]
                ref=choices[r["cid"],b,r["method"]]
                require((r["nominal"],r["selected"])==(ref["shortlist"],ref["chosen"]))
                require(r["group"]==all_cases[r["cid"]]["group"])
                suffix="_signs"
                order=r["nominal"].split()
            else:
                suffix=""
                order=r["nominal3"].split()
            s=r["v16"+suffix]
            earlier=r["v15"+suffix]
            require(len(s)==len(earlier)==45)
            blocked=defaultdict(set)
            for (i,j),old,z in zip(pair_key,earlier,s,strict=True):
                require(old=="?" or z==old)
                if z=="?":
                    blocked[i].add(j)
                    blocked[j].add(i)
                else:
                    a,d=(j,i) if z==">" else (i,j)
                    blocked[d].add(a)
            k=0
            for p in order:
                if blocked[p]-set(order[:k]):
                    break
                k+=1
            require(k==int(r["v16_fixed"]))
            if earlier!=s:
                changes.append((sample,r))
            if sample=="fresh" and k<len(order):
                possibilities={p for p in NAMES}
                for (i,j),z in zip(pair_key,s):
                    if z!="?":
                        possibilities.discard(i if z==">" else j)
                first=" ".join(p for p in NAMES if p in possibilities)
                unresolved.append(dict(cid=r["cid"],group=r["group"],method=r["method"],probes=b,
                    nominal=r["nominal"],fixed_prefix=k,first_survivors=first,
                    selected=r["selected"],selection_fixed=r["v16_outcome"]))
            if sample=="fresh" and b=="3":
                require(min(order,key=lambda p:F(probes[r["cid"]][p]))==r["selected"])
    write(out/"unresolved.csv",unresolved)
    # Check on the grouped and repeated units individually.
    open_first=[r for r in unresolved if not r["fixed_prefix"] and r["probes"]=="0"]
    require(len(open_first)==20 and {r["group"] for r in open_first}=={"354"})
    require({r["first_survivors"] for r in open_first}=={"g64 g256"})
    require({r["cid"] for r in unresolved if r["method"]=="plus"}=={"2883","2888"})
    require(not changes,"reported unchanged signs would be false")
    for r in records:
        require((r["v15_outcome"],r["v15_fixed"])==(r["v16_outcome"],r["v16_fixed"]))
    by=defaultdict(set)
    for c in all_cases.values():
        by[c["prefix_sha"]].add(c["group"])
    require(len(by)==288 and all(len(t)==1 for t in by.values()))
    require(len({c["seed"] for c in all_cases.values()})==32)
    better=read(out,"fresh_changes")
    require({r["stage"] for r in better}=={"if_three_halves"})
    require({r["group"] for r in better}=={"141","354"})
    return dict(archive_input_methods=1112,policy_records=len(records),matched_price_features=33000,
                 selection_medians=24000,changed_sign_vectors=len(changes),open_prefixes=["354"],
                 unchanged_certifications=True,primary_groups=64,all_prefixes=288,all_seeds=32)


def sanity(out,retrospective):
    rows=read(out,"margins")
    require([r["strict"] for r in rows]==["0","0","0","1"])
    require(PAD*2000000>=S>(PAD-1)*2000000)
    require(retrospective["wins"]==9)
    require(abs(D(retrospective["switch_all"])-D("1.00024116949185"))<D("1e-13"))
    require(abs(D(retrospective["hindsight"])-D("1.00027917045897"))<D("1e-13"))
    return True
