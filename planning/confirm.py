"""Confirm the frozen planners on previously unused seeds and two batch sizes."""
from collections import defaultdict
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter_ns as ns
from policy import trace, proposals, NAMES
from screening import guard, cut_prices, retain
from report import mean_ratio, correlation
from evidence import (ROOT, read, load, definitions, np, checked, SELECTION, REPS,
                      common, save_csv, stats)

PHASES=("confirm_small","confirm_large")
ROUNDS=5


def pilot_order(folder):
    data=read(folder/"pilot/times.csv")
    return {p:mean_ratio([float(v["trial5_us"]) for v in data if v["plan"]==p])
            for p in NAMES}


def bootstrap(values, by_pattern=False):
    # Four observations per (h, pattern) from two seeds and two batch sizes.
    # Same h and pattern order in each size. Jointly sample the clustered contrasts.
    v=np.log(values).reshape(2,3,8,2).mean(axis=(0,3))
    x=v.mean(axis=0) if by_pattern else v.reshape(-1)
    rng=np.random.default_rng(882)
    draws=rng.choice(x,(10000,len(x))).mean(axis=1)
    return [round(float(y),6) for y in np.exp(np.quantile(draws,[.025,.975]))]


def assess(src,out,record=False):
    prior=pilot_order(src)
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    extra=out/"confirmation"
    extra.mkdir(exist_ok=True,parents=True)
    tall=defaultdict(list)
    for phase in PHASES:
        where=out/phase
        where.mkdir(exist_ok=True,parents=True)
        info,res,cap,events=load(phase,src/phase)
        jobs=definitions(phase)
        costs=[] if record else read(src/phase/"preparation.csv")
        predictions,totals,details,screens=[],[],[],[]
        for k,job in enumerate(jobs):
            h,n,kind,seed=job
            x=checked(model,jobs,cap,k,["byte"]+NAMES)
            rec=events[k]
            totals.extend(stats(k,job,rec))
            for it in range(-1,ROUNDS if record else 0):
                t=ns()
                features=trace(x,h,res[h],info)
                t1=ns()
                ranks=proposals(features,seed,prior)
                t2=ns()
                screened=retain(x,h)
                t3=ns()
                ranks["guard"]=guard(x)
                t4=ns()
                if it>=0:
                    costs.append(dict(case=k,it=it,trace_us=(t1-t)/1000,rank_all_us=(t2-t1)/1000,
                                      independent_cut_us=(t3-t2)/1000,guard_us=(t4-t3)/1000))
            assert ranks["geometry"]==ranks["arithmetic"]
            assert cut_prices(x,h)=={r["plan"]:r["cut"] for r in features}
            assert screened==ranks["cut"][:5]
            big=np.median([float(v["trace_us"])+float(v["rank_all_us"]) for v in costs if int(v["case"])==k])
            cheap={method:float(np.median([float(v[key]) for v in costs if int(v["case"])==k]))
                   for method,key in [("cut","independent_cut_us"),("guard","guard_us")]}
            # Read-only pilot order and random ordering need no address trace.
            cheap.update(prior=0,random=0)
            measured={p:float(np.median(a[SELECTION:,0])) for p,a in rec.items()}
            wall={p:float(np.median(a[SELECTION:,1])) for p,a in rec.items()}
            train={p:float(np.median(a[:SELECTION,0])) for p,a in rec.items()}
            best=min(measured[p] for p in NAMES)
            winners={p for p in NAMES if measured[p]==best}
            near={p for p in NAMES if measured[p]<=1.05*best}
            for row in features:
                predictions.append(dict(case=k,**row,measured_us=measured[row["plan"]]))
            for method,order in ranks.items():
                take=order[:3]
                chosen=[min(order[:i],key=train.get) for i in range(1,4)]
                sel=chosen[-1]
                first=next(i for i,p in enumerate(order,1) if p in near)
                first_chosen=next((i for i in range(1,11) if min(order[:i],key=train.get) in near),11)
                cal=sum(rec[p][:SELECTION,0].sum()*REPS+float(cap[k,p]["capture_16_us"]) for p in take)
                trace_time=cheap.get(method,big)
                setup=trace_time+cal
                row=dict(**common(k,job),rule=method,ranking=" ".join(order),selected=sel,
                    gpu_us=measured[sel],host_us=wall[sel],oracle_us=best,
                    oracle=" ".join(sorted(winners)),packed_us=measured["packed"],byte_us=measured["byte"],
                    top1=measured[chosen[0]]/best,top2=measured[chosen[1]]/best,top3=measured[sel]/best,
                    first_5pct=first,first_selected_5pct=first_chosen,within5=int(sel in near),
                    trace_us=trace_time,calibration_us=cal,setup_us=setup,
                    coverage_5pct=int(bool(near&set(take))))
                for key,v in list(row.items()):
                    if isinstance(v,(float,np.floating)):
                        row[key]=round(float(v),8)
                details.append(row)
                keep=set(order[:5])
                srow=dict(case=k,rule=method,retained=len(keep),
                          all_best_lost=int(not (winners&keep)),
                          lost_optima=len(winners-keep),optima=len(winners),
                          all_near_lost=int(not (near&keep)),lost_near=len(near-keep),near=len(near),
                          ratio=round(min(measured[p] for p in keep)/best,8))
                screens.append(srow)
                tall[method].append((row,srow))
        assert len(costs)==len(jobs)*ROUNDS
        if record:
            save_csv(where/"preparation.csv",costs)
        for f,rows in [("selection",details),("features",predictions),("times",totals),("screen",screens)]:
            save_csv(where/(f+".csv"),rows)
    summary=[]
    for rule,items in tall.items():
        rows=[p[0] for p in items]
        screens=[p[1] for p in items]
        s=dict(rule=rule,n=len(rows))
        for key in ("top1","top2","top3"):
            s[key]=round(mean_ratio([r[key] for r in rows]),6)
        for key in ("first_5pct","first_selected_5pct"):
            s[key]=round(float(np.mean([r[key] for r in rows])),4)
        for key in ("within5","coverage_5pct"):
            s[key]=sum(r[key] for r in rows)
        for key in ("trace_us","setup_us"):
            s[key]=round(float(np.median([r[key] for r in rows])),3)
        for key in ("all_best_lost","lost_optima","optima","all_near_lost","lost_near","near"):
            s[key]=sum(r[key] for r in screens)
        for repeat in (100,10000,1000000):
            s[f"packed_over_{repeat}"]=round(mean_ratio([r["packed_us"]/(r["gpu_us"]+r["setup_us"]/repeat)
                                                       for r in rows]),6)
        summary.append(s)
    save_csv(extra/"summary.csv",summary)
    contrasts=[]
    for rule in tall:
        for against in ["packed","hardware","guard","replacement","prior","geometry"]:
            if against==rule:
                continue
            for metric in ("gpu_us","host_us"):
                if metric=="host_us" and against=="packed":
                    continue
                ratios=[(r["packed_us"] if against=="packed" else tall[against][i][0][metric])/r[metric]
                        for i,(r,_) in enumerate(tall[rule])]
                lo,hi=bootstrap(ratios)
                pla,pha=bootstrap(ratios,True)
                contrasts.append(dict(rule=rule,against=against,metric=metric,ratio=round(mean_ratio(ratios),6),
                     lo=lo,hi=hi,pattern_lo=pla,pattern_hi=pha,
                     wins=sum(y>1 for y in ratios),ties=sum(y==1 for y in ratios),
                     losses=sum(y<1 for y in ratios)))
    save_csv(extra/"contrasts.csv",contrasts)
    print("Verified",sum(len(v) for v in tall.values()),"decisions across",len(tall["guard"]),"confirmation cases")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--src",type=Path,default=ROOT/"planning/results")
    p.add_argument("--out",type=Path,default=ROOT/"rerun")
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        with TemporaryDirectory() as tmp:
            out=Path(tmp)
            assess(a.src,out)
            for path in out.rglob("*.csv"):
                assert path.read_bytes()==(a.src/path.relative_to(out)).read_bytes(),path
            print("Confirmation replay passed")
    else:
        assess(a.src,a.out,True)
