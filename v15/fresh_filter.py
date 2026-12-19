"""Post-hoc. List proofs use no timing. Outcome proofs condition on stored probe medians."""
from collections import Counter,defaultdict
from fractions import Fraction
from statistics import median
import numpy as np
import capture
import design as d
from support import HERE,BASE,NAMES,MODEL,compare_or_write,read,save,record,require,rows
from filter15 import certified,UNIT,PAD,MICRO
from trace_inputs import walk,capture as histogram


def check(order,boxes,counts,extra,probe,chosen):
    # A list is certified only if each of its entries is forced at that position.
    # The exact score is P_i/median(P) + extra_i. Equal histograms share one P.
    lo=[v[0]-PAD for v in boxes]
    hi=[v[1]+PAD for v in boxes]
    low,high=median(list(map(Fraction,lo))),median(list(map(Fraction,hi)))
    require(0<low<=high)
    def ahead(i,j):
        gap=extra[i]-extra[j]
        if counts[i]==counts[j]:
            require(boxes[i]==boxes[j])
            return gap<0 or gap==0 and i<j
        # Cross-multiply the positive median. Allow either direction of the score gap.
        return hi[i]-lo[j]+gap*(high if gap>0 else low)<0
    rest=list(range(len(NAMES)))
    stable=0
    for name in order:
        i=NAMES.index(name)
        rest.remove(i)
        if not all(ahead(i,j) for j in rest):
            break
        stable+=1
    if stable==len(order) or len(order)==1:
        return stable,stable==len(order)
    # All potential alternatives are tested against the original five selection blocks only.
    ids=range(len(NAMES))
    sure={(i,j) for i in ids for j in ids if i!=j and ahead(i,j)}
    poss=[i for i in ids if sum((j,i) in sure for j in ids)<3]
    forced=[i for i in ids if sum((i,j) in sure for j in ids)>=len(NAMES)-3]
    w=NAMES.index(chosen)
    time=[probe[p] for p in NAMES]
    fixed=w in forced and all(i==w or time[w]<time[i] or time[w]==time[i] and (w,i) in sure for i in poss)
    return stable,fixed


def run(out):
    require(__debug__)
    root=HERE/"raw"
    stage="confirm"
    model=read(root/stage/"model.json")
    meta=read(root/stage/"startup.json")
    tables=dict(np.load(MODEL,allow_pickle=False))
    ids={(int(r["offset_16"]),int(r["warps"]),int(r["mask"])):int(r["id"])
         for r in rows(BASE/"trace_study"/"results"/"catalog.csv")}
    certs=[]
    results=[]
    summary=defaultdict(Counter)
    for spec in d.groups(stage):
        group,seed,h,kind=spec
        resource=meta["modules"][str(h)]["resources"]
        full=d.cases.prepare(tables,h,max(d.SIZES),kind,seed)[0]
        x=full[:d.SAMPLE]
        prefix=d.cases.sha(x)
        codes=((x[:,None,:]//np.array([1,1<<h,1<<(2*h)],np.int64)[None,:,None])%(1<<h)).tolist()
        before,after,counts,nominal=[],[],[],[]
        for name in NAMES:
            hist,row=histogram(full,h,name,resource[name],meta["info"])
            require(hist==walk(codes,h,name))
            geom=round(row["geometry"]*MICRO)
            p=dict(name=name,counts=hist,geometry=geom,hardware=round(row["hardware"]*MICRO))
            a,b,info=certified(p)
            before.append(a)
            after.append(b)
            counts.append(hist)
            nominal.append(geom)
            code=" ".join(f"{i}x{v}" for i,v in sorted((ids[k],v) for k,v in hist.items()))
            certs.append(dict(group=group,seed=seed,h=h,kind=kind,plan=name,nominal_micro=geom,
                              common=info["common"],v14_units=a[0],v15_units=b[0],upper_units=b[1],types=code))
        items=capture.read_group(capture.path_for(root,stage,group))
        for item in items:
            r=item["case"]
            require(r["prefix_sha"]==prefix and r["group"]==group)
            feats=item["features"]
            require([v["plan"] for v in feats]==NAMES)
            require([round(v["geometry"]*MICRO) for v in feats]==nominal)
            primary=d.primary(h,kind,r["arm"])
            probe=capture.median_map(item,"select")
            for b in (0,3):
                for method in ("price","combined","plus"):
                    entry=next(v for v in item["decisions"] if v["probes"]==b and v["method"]==method)
                    order=entry["shortlist"].split()
                    require(len(order)==(b or 1))
                    if method=="price":
                        values=[1]*10
                    elif method=="combined":
                        values=[Fraction(str(v["hardware"])) for v in feats]
                    else:
                        key=d.key(h,r["n"],bool(r["period"]) if model["best"][str(b)]=="period" else None)
                        values=[Fraction(model["cost"][key][p]) for p in NAMES]
                    den=median(list(map(Fraction,values)))
                    extra=[v/den for v in values]
                    m=median(list(map(Fraction,nominal)))
                    exact=sorted(range(10),key=lambda i:nominal[i]/m+extra[i])
                    require(order==[NAMES[i] for i in exact[:len(order)]],"nominal order",r["cid"],method,b)
                    require(d.pick(order,probe)==entry["chosen"])
                    prev,prev_choice=check(order,before,counts,extra,probe,entry["chosen"])
                    new,new_choice=check(order,after,counts,extra,probe,entry["chosen"])
                    require(new>=prev and new_choice>=prev_choice)
                    results.append(dict(cid=r["cid"],group=group,primary=int(primary),probes=b,
                                method=method,order=" ".join(order),v14_fixed=prev,v15_fixed=new,
                                chosen=entry["chosen"],v14_outcome=int(prev_choice),v15_outcome=int(new_choice)))
                    for cohort in (["all","primary"] if primary else ["all"]):
                        summary[cohort,b,method].update(cases=1,v14_first=int(prev>0),v15_first=int(new>0),
                            v14_list=int(prev==len(order)),v15_list=int(new==len(order)),
                            v14_outcome=int(prev_choice),v15_outcome=int(new_choice))
    require(len(certs)==2880 and len(results)==14400)
    data=[dict(cohort=k,probes=b,method=m,**counts) for (k,b,m),counts in sorted(summary.items())]
    save(out/"histograms.csv",certs)
    save(out/"lists.csv",results)
    save(out/"coverage.csv",data)
    record(out/"summary.json",dict(post_hoc=True,unit=UNIT,groups=288,methods=3,checks=len(results),coverage=data))
    for r in data:
        print(r,flush=True)


if __name__=="__main__":
    compare_or_write(run,HERE/"results"/"fresh")
