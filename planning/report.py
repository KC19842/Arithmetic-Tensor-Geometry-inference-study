"""Deterministic offline planner replay. A full trace is available to every selector."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter_ns as ns
from policy import NAMES, trace, proposals, screen, np
from evidence import (ROOT, load, definitions, np, checked, intervals, SELECTION, REPS, common,
                      read, save_csv, stats)

BUDGET=3


def mean_ratio(values):
    return float(np.exp(np.mean(np.log(values))))


def ci(values):
    # Cluster the two seeds for each (depth, batch, pattern) together.
    v=np.log(np.asarray(values)).reshape(-1,2).mean(axis=1)
    rng=np.random.default_rng(882)
    sample=np.exp(rng.choice(v,(4000,len(v)),replace=True).mean(axis=1))
    return [round(float(x),6) for x in np.quantile(sample,[.025,.975])]


def midrank(values):
    x=np.asarray(values)
    return ((x[:,None]>x).sum(axis=1)+.5*(x[:,None]==x).sum(axis=1))


def correlation(a,b):
    return round(float(np.corrcoef(midrank(a),midrank(b))[0,1]),6)


def run(phase,src,out,prior=None,bench=False):
    out.mkdir(exist_ok=True,parents=True)
    jobs=definitions(phase)
    info,resources,cap,times=load(phase,src)
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    totals,plans,rejections,predictions,costs,controls=[],[],[],[],[],[]
    if not bench:
        costs=read(src/"preparation.csv")
        assert len(costs)==len(jobs)*5
    learned={name:[] for name in NAMES}
    for k,job in enumerate(jobs):
        h,n,kind,seed=job
        x=checked(model,jobs,cap,k,["byte"]+NAMES)
        rec=times[k]
        base=common(k,job)
        totals.extend(stats(k,job,rec))
        for rep in range(-1,5 if bench else 0):
            start=ns()
            features=trace(x,h,resources[h],info)
            ranked=ns()
            orders=proposals(features,seed,prior)
            coarse=screen(features)
            end=ns()
            if rep>=0:
                costs.append(dict(case=k,rep=rep,trace_us=(ranked-start)/1000,rank_all_us=(end-ranked)/1000))
        assert orders["arithmetic"]==orders["geometry"] and coarse==orders["cut"][:5]
        prep=np.median([float(r["trace_us"])+float(r["rank_all_us"]) for r in costs if int(r["case"])==k])
        by_name={row["plan"]:row for row in features}
        if phase=="pilot":
            controls.append(dict(case=k,kind=kind,memo_near=by_name["memo_near"]["evals"],
                                 memo_far=by_name["memo_far"]["evals"],staged_hits=by_name["tile8"]["shared_reads"]))
            if kind in ("near","far"):
                assert controls[-1]["memo_"+kind]==len(x[:2048])//2
                assert controls[-1]["memo_"+("near" if kind=="far" else "far")]==2048
            if kind=="hot":
                assert controls[-1]["staged_hits"]==2048*12
        gpu={name:float(np.median(rec[name][SELECTION:,0])) for name in rec}
        host={name:float(np.median(rec[name][SELECTION:,1])) for name in rec}
        train={name:float(np.median(rec[name][:SELECTION,0])) for name in NAMES}
        optimum=min(gpu[a] for a in NAMES)
        best={a for a in NAMES if gpu[a]==optimum}
        near={a for a in NAMES if gpu[a]<=1.05*optimum}
        for name in NAMES:
            learned[name].append(train[name]/min(train.values()))
            predictions.append(dict(case=k,**by_name[name],measured_us=gpu[name]))
        for rule,order in orders.items():
            # Coarse independent screen uses the first five cut candidates.
            keep=set(order[:5])
            rejections.append(dict(case=k,rule=rule,discarded=len(NAMES)-len(keep),
                                   all_best_lost=int(not best&keep),all_near_lost=int(not near&keep),
                                   near_total=len(near),near_rejected=len(near-keep),
                                   remaining_ratio=round(min(gpu[i] for i in keep)/optimum,6)))
            take=order[:BUDGET]
            chosen=[min(take[:j],key=train.get) for j in range(1,BUDGET+1)]
            name=chosen[-1]
            first=next(j for j,a in enumerate(order,1) if a in near)
            # Conservative shared instrumentation overhead. A pilot-only prior or random choice
            # can bypass the address trace entirely. Exclude validation and host transfers.
            setup=sum(float(cap[k,a]["capture_16_us"])+REPS*rec[a][:SELECTION,0].sum() for a in take)
            trace_cost=float(prep) if rule not in ("prior","random") else 0.
            setup+=trace_cost
            metric=rule if rule in ("hardware","geometry","arithmetic","cut") else None
            rho=correlation([by_name[n][metric] for n in NAMES],[gpu[n] for n in NAMES]) if metric else ""
            plans.append(dict(case=k,rule=rule,order=" ".join(order),chosen=name,first_near=first,
                       budget=3,first_ratio=round(gpu[chosen[0]]/optimum,6),
                       second_ratio=round(gpu[chosen[1]]/optimum,6),gpu_us=gpu[name],host_us=host[name],
                       best_us=optimum,ratio=round(gpu[name]/optimum,6),
                       packed_over_plan=round(gpu["packed"]/gpu[name],6),rho=rho,
                       modeled_setup_us=round(setup,3),**{f"packed_over_{i}":round(gpu["packed"]/(gpu[name]+setup/i),6)
                                                    for i in (100,10000,1000000)}))
    if bench:
        save_csv(out/"preparation.csv",costs)
    for file,arr in [("times",totals),("features",predictions),("selection",plans),("screen",rejections)]:
        save_csv(out/(file+".csv"),arr)
    if controls:
        save_csv(out/"controls.csv",controls)
    baseline=[r for r in plans if r["rule"]=="hardware"]
    summary=[]
    for rule in orders:
        group=[r for r in plans if r["rule"]==rule]
        dropped=[r for r in rejections if r["rule"]==rule]
        rel=[v["gpu_us"]/r["gpu_us"] for r,v in zip(group,baseline,strict=True)]
        lo,hi=ci(rel)
        summary.append(dict(rule=rule,cases=len(group),
                  **{col:round(mean_ratio([r[col] for r in group]),6) for col in
                     ("first_ratio","second_ratio","ratio","packed_over_plan","packed_over_100",
                      "packed_over_10000","packed_over_1000000")},
                  hardware_over_rule=round(mean_ratio(rel),6),lo=lo,hi=hi,
                  within_5pct=sum(r["gpu_us"]<=r["best_us"]*1.05 for r in group),
                  top3_within_10pct=sum(min(float(np.median(times[r["case"]][a][SELECTION:,0]))
                      for a in r["order"].split()[:3])<=1.1*r["best_us"] for r in group),
                  mean_profiles_to_5pct=round(float(np.mean([r["first_near"] for r in group])),4),
                  lost_best=sum(r["all_best_lost"] for r in dropped),
                  lost_near=sum(r["all_near_lost"] for r in dropped),
                  rejected_near=sum(r["near_rejected"] for r in dropped),
                  total_near=sum(r["near_total"] for r in dropped),
                  median_rho=round(float(np.median([r["rho"] for r in group])),6) if group[0]["rho"]!="" else ""))
    save_csv(out/"summary.csv",summary)
    if phase=="pilot":
        lookup={(r["case"],r["plan"]):r["gpu_us"] for r in totals}
        win=[min(NAMES,key=lambda a:lookup[k,a]) for k in range(len(jobs))]
        control=any(all(lookup[k,"packed"]/lookup[k,"memo_"+kind]>=1.05
                        for k,job in enumerate(jobs) if job[2]==kind) for kind in ("near","far"))
        rank=[r for r in plans if r["rule"]=="geometry"]
        count=sum(min(lookup[r["case"],a] for a in r["order"].split()[:3])<=1.1*r["best_us"] for r in rank)
        passed=len(set(win))>=2 and control and len({r["order"] for r in rank})>1 and count>=len(jobs)/2
        print("Pilot gate",passed,"top three within 10%",count,"wins",win)
        if not passed:
            raise RuntimeError("Pilot gate failed. Do not extend this run.")
    print(phase,"verified",len(totals),"plans by case",len(plans),"decisions")
    return {n:mean_ratio(v) for n,v in learned.items()}


def replay(src,out,bench,pilot_only=False):
    prior=run("pilot",src/"pilot",out/"pilot",bench=bench)
    if not pilot_only:
        run("expanded",src/"expanded",out/"expanded",prior,bench)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--src",type=Path,default=ROOT/"planning/results")
    parser.add_argument("--out",type=Path,default=ROOT/"rerun")
    parser.add_argument("--verify",action="store_true")
    parser.add_argument("--pilot-only",action="store_true")
    a=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        with TemporaryDirectory() as tmp:
            out=Path(tmp)
            replay(a.src,out,False,a.pilot_only)
            for p in out.rglob("*.csv"):
                assert p.read_bytes()==(a.src/p.relative_to(out)).read_bytes(),p
            print("Offline replay passed")
    else:
        replay(a.src,a.out,True,a.pilot_only)
