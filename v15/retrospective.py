"""Rebuild the V14 winner/timing join independently of all saved performance summaries."""
from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import combinations,product
from statistics import median
import numpy as np
from support import BASE,HERE,MODEL,ALL,NAMES,SIMPLE,require,unique,check_base,rows,save,record,compare_or_write
import cases

T=BASE/"trace_study/results"
V=BASE/"unrestricted/results"
P=BASE/"planning/results"
PAIRS=list(combinations(NAMES,2))
PANELS=("pilot","expanded","confirm_small","confirm_large","live")
MICRO=D(1000000)


def key(r):
    return r["panel"],int(r["case"])


def meta(r):
    return int(r["h"]),int(r["n"]),r["kind"],int(r["seed"])


def winners(s):
    require(len(s)==45 and set(s)<=set("=<>?"))
    lost={i if c==">" else j for (i,j),c in zip(PAIRS,s) if c!="?"}
    return [p for p in NAMES if p not in lost]


def swap(i,f):
    # Reconstruct both synthetic inputs without importing trace_study.
    z=np.arange(8192,dtype=np.int32)%256
    z[[129,225]]=0,96
    z[161:170:2]=z[32:42:2]
    z[227:244:2]=z[64:82:2]
    z[171:184:2]=z[98:112:2]
    if i:
        z[[129,225]]=z[[225,129]]
    a=64+z//2
    c=z%2*64+z//2%64
    x=np.stack([a,a+128,c,c+256],axis=1)*(1+512+512**2)
    y=(cases.score(x,f,9)%(1<<26)).astype(np.int32)
    return x,f,None,y


def inputs():
    require(cases.NAMES==NAMES and [(p,b) for p,b,*_ in cases.MENU if p in SIMPLE]==[("packed",128),("g64",64),("g256",256)])
    pk=rows(BASE/"price_feasibility/results/pair_key.csv")
    require([(r["first"],r["second"]) for r in pk]==PAIRS)
    with np.load(MODEL,allow_pickle=False) as f:
        model=dict(f)
    hashes={}
    jobs={}
    events={}
    nrecords=0
    nchecks=0
    for panel in PANELS:
        root=P/panel
        specs=(cases.definitions(panel) if panel!="live" else
            [(h,65536,k,s) for h,k,s in product((7,8,9),("pairs","stride","prefix8","shift"),(4213,4703,5479))])
        checks=unique(rows(root/"checks.csv"),lambda r:(int(r["case"]),r["plan"]))
        require(set(checks)==set(product(range(len(specs)),ALL)))
        nchecks+=len(checks)
        raw=rows(root/("evaluation.csv" if panel=="live" else "events.csv"))
        nrecords+=len(raw)
        obs=unique(raw,lambda r:(int(r["case"]),int(r["trial"]),r["plan"]))
        positions=unique(raw,lambda r:(int(r["case"]),int(r["trial"]),int(r["pos"])))
        require(set(obs)==set(product(range(len(specs)),range(20),ALL)))
        require(set(positions)==set(product(range(len(specs)),range(20),range(11))))
        for i,job in enumerate(specs):
            k=panel,i
            jobs[k]=job
            x,f,_,y=cases.prepare(model,*job)
            hashes[k]=tuple(cases.sha(z) for z in (x,f,y))
            for name in ALL:
                r=checks[i,name]
                require(hashes[k]==tuple(r[col+"_hash"] for col in ("input","table","output")),k,name)
                vals=[D(obs[i,t,name]["us"]) for t in range(20)]
                require(all(v.is_finite() and v>0 for v in vals))
                events[k+(name,)]=median(vals[5:20])
    extra=unique(rows(T/"new_inputs.csv"),key)
    require(set(extra)==set(product(["new"],range(384))))
    for k,r in extra.items():
        h,rem=divmod(k[1],128)
        pattern,offset=divmod(rem,16)
        job=(7+h,8192,("pairs","uniform","repeat256","anchor","mixed","stride","prefix8","shift")[pattern],18001+offset)
        require(job==meta(r))
        jobs[k]=job
        x,f,_,y=cases.prepare(model,*job)
        hashes[k]=tuple(cases.sha(z) for z in (x,f,y))
        require(hashes[k]==(r["input_hash"],r["table_hash"],r["score_hash"]),k)
    swap_raw=unique(rows(T/"swap_inputs.csv"),lambda r:int(r["swap"]))
    require(set(swap_raw)=={0,1})
    for i,r in swap_raw.items():
        k="swap",i
        jobs[k]=(9,8192,"swap","")
        x,f,_,y=swap(i,model["f9"])
        hashes[k]=tuple(cases.sha(z) for z in (x,f,y))
        require(hashes[k]==(r["input_sha"],r["table_sha"],r["output_sha"]),k)
    return jobs,hashes,events,nrecords,nchecks


def plans(jobs):
    result={}
    for file in ["histograms","new_h7","new_h8","new_h9","swap"]:
        for row in rows(T/(file+".csv")):
            k=row.get("panel","swap" if file=="swap" else "new"),int(row.get("case",row.get("swap")))
            if file=="histograms":
                require(meta(row)==jobs[k])
            elif file.startswith("new"):
                require(int(file[-1])==jobs[k][0])
            pk=k+(row["plan"],)
            require(pk not in result,pk)
            unit=MICRO if file=="swap" else D(1)
            g=D(row.get("geometry",row.get("base")))/unit
            h=D(row["hardware"])/unit
            require(g>0 and h>0)
            result[pk]=(g,h)
    universe={k+(p,) for k in jobs for p in NAMES}
    require(universe==set(result)==set(unique(rows(V/"plans.csv"),lambda r:key(r)+(r["plan"],))))
    return result


def order(k,cols,combined):
    v={p:cols[k+(p,)] for p in NAMES}
    gm,hm=[median([a[j] for a in v.values()]) for j in range(2)]
    cost={p:g*hm+(h*gm if combined else 0) for p,(g,h) in v.items()}
    return "".join("<" if cost[i]<cost[j] else ">" if cost[i]>cost[j] else "=" for i,j in PAIRS)


def calculate(out):
    files=check_base()
    jobs,hashes,times,nevents,nchecks=inputs()
    candidate=plans(jobs)
    signs=unique(rows(V/"signs.csv"),lambda r:key(r)+(r["mode"],))
    require(set(signs)=={k+(m,) for k in jobs for m in ("price","mixed")})
    summaries=[]
    remaining={}
    exact={}
    audit=[]
    for k,(h,n,kind,seed) in jobs.items():
        for mode in ("price","mixed"):
            ref=signs[k+(mode,)]
            expected=order(k,candidate,mode=="mixed")
            win=winners(expected)
            require(ref["exact"]==expected and win==[ref["old_winner"]],k,mode)
            new=winners(ref["centers"])
            require(ref["remaining"]==" ".join(new) and new,k,mode)
            remaining[k+(mode,)]=new
            exact[k+(mode,)]=win[0]
        row=dict(panel=k[0],case=k[1],h=h,n=n,kind=kind,seed=seed,exact=exact[k+("price",)],
                 price=" ".join(remaining[k+("price",)]),mixed=" ".join(remaining[k+("mixed",)]),
                 input_sha=hashes[k][0],table_sha=hashes[k][1],output_sha=hashes[k][2])
        timing={p:times.get(k+(p,),"") for p in ALL}
        for p in NAMES:
            g,c=candidate[k+(p,)]
            audit.append(dict(panel=k[0],case=k[1],plan=p,price=g,hardware=c,eval_us=timing[p]))
        if timing["packed"]!="":
            best=min(timing[p] for p in NAMES)
            tied=" ".join(sorted(p for p in NAMES if timing[p]==best))
        else:
            best=tied=""
        row.update({p:timing[p] for p in SIMPLE})
        row.update(fastest=tied,best=best,byte=timing["byte"],
                   same_hardware=int(len({candidate[k+(p,)][1] for p in SIMPLE})==1))
        summaries.append(row)
    save(out/"joined.csv",summaries)
    save(out/"plans.csv",audit)
    opened=[r for r in summaries if len(r["price"].split())>1]
    save(out/"open.csv",opened)
    timed=[r for r in opened if r["best"]!=""]
    expected=unique(rows(HERE/"brief_table.csv"),key)
    got=unique(timed,key)
    diffs=[]
    for k in sorted(expected.keys()|got.keys()):
        if k not in expected or k not in got:
            diffs.append([list(k),"membership",k in expected,k in got])
            continue
        for col,want in expected[k].items():
            x=got[k][col]
            actual=f"{x:.3f}" if col in SIMPLE else str(x)
            if want!=actual:
                diffs.append([list(k),col,want,actual])
    confirm=[]
    for r in summaries:
        if not r["panel"].startswith("confirm_"):
            continue
        k=key(r)
        old=r["exact"]
        pool=remaining[k+("price",)]
        require(old in pool)
        new=min(pool,key=lambda p:times[k+(p,)])
        a,b=times[k+(old,)],times[k+(new,)]
        confirm.append(dict(panel=k[0],case=k[1],open=int(len(pool)>1),exact=old,hindsight=new,
            original_us=a,hindsight_us=b,oracle_us=r["best"],original_within=int(a<=r["best"]*D("1.05")),
            hindsight_within=int(b<=r["best"]*D("1.05")),ratio=a/b))
    save(out/"counterfactual.csv",confirm)
    factor=(sum(r["ratio"].ln() for r in confirm)/len(confirm)).exp()
    control=next(r for r in summaries if key(r)==("expanded",12))
    stats=dict(v14_files=files,cases=len(jobs),plans=len(candidate),event_rows=nevents,check_rows=nchecks,
               hashes_reconstructed=len(hashes),price_open=len(opened),open_patterns=dict(Counter(r["kind"] for r in opened)),
               timed_open=len(timed),control_64=str(control["g64"]),control_256=str(control["g256"]),
               confirm_cases=len(confirm),confirm_open=sum(r["open"] for r in confirm),
               changed=sum(r["exact"]!=r["hindsight"] for r in confirm),
               gain=float(factor),before=sum(r["original_within"] for r in confirm),after=sum(r["hindsight_within"] for r in confirm),
               both_open_same=all(r["price"]==r["mixed"]=="g64 g256" and r["same_hardware"] and r["h"]==8
                                  for r in summaries if " " in r["price"] or " " in r["mixed"]))
    for col,want in dict(price_open=36,open_patterns={"pairs":22,"repeat256":14},timed_open=14,confirm_cases=96,
                         confirm_open=8,before=63,after=64,both_open_same=True).items():
        if stats[col]!=want:
            diffs.append([col,want,stats[col]])
    for name,x,want in [("gain",f"{factor:.5f}","1.00198"),("case12g64",f'{control["g64"]:.3f}',"6.910"),
                        ("case12g256",f'{control["g256"]:.3f}',"6.922")]:
        if x!=want:
            diffs.append([name,want,x])
    stats["disagreements"]=diffs
    record(out/"summary.json",stats)
    print(stats,flush=True)


def run(out):
    with localcontext() as ctx:
        ctx.prec=44
        calculate(out)


if __name__=="__main__":
    compare_or_write(run,HERE/"results/archive")
