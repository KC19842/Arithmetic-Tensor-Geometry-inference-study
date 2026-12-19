"""Validate the timing records and regenerate every V15 engineering table offline."""
import argparse
from collections import Counter,defaultdict
from datetime import datetime
from functools import partial
import math
from pathlib import Path
from statistics import median
import numpy as np
from support import (HERE,BASE,MODEL,NAMES,SIMPLE,ALL,unique,require,read,save,record,digest,
                     hash_obj,check_base,use_temp)
import capture as c
import design as d
import analysis15 as a

def deployment(phase,root):
    folder=root/phase
    done=read(folder/"complete.json")
    meta=read(folder/"startup.json")
    require(meta["stage"]==phase and meta["lock"]==c.verify_lock())
    for name in ("model","start","startup"):
        require(done[name]==digest(folder/(name+".json")),phase,name)
    require(meta["model"]==done["model"])
    require(datetime.fromisoformat(read(c.LOCK)["timestamp"])<=datetime.fromisoformat(meta["start_utc"])
            <=datetime.fromisoformat(done["end_utc"]))
    require({p.name for p in folder.glob("group*")}==set(done["groups"])==
            {c.path_for(root,phase,x[0]).name for x in c.specs(phase)})
    for name,value in done["groups"].items():
        require(digest(folder/name)==value,phase,name)
    for h,module in meta["modules"].items():
        require(module["compile_ms"]>0)
        res=module["resources"]
        require(set(res)==set(ALL))
        for plan,block,steps,pre in d.cases.MENU:
            r=res[plan]
            require((block,steps,pre,int(h))==(r["block"],r["per"],r["rows"],r["h"]))
            require(r["dynamic_smem"]==3*pre*(1<<int(h))//2 and r["symbol"] in module["log"])
            require(block*r["active_blocks"]/meta["info"]["max_threads_per_multi_processor"]==r["occupancy"])
    model=read(folder/"model.json")
    require(model==c.learn(root,phase),"development dependency",phase)
    return meta,model


def duration(x):
    require(math.isfinite(x) and x>0)
    return x


def verify_block(item,phase):
    cid=item["case"]["cid"]
    require(item["decision_after_blocks"]==8 and item["checked_blocks"]==11*len(item["blocks"]))
    for captured,(stage,j,order) in zip(item["blocks"],d.permutations(cid,phase),strict=True):
        require(captured[:3]==[stage,j,order] and len(captured[3])==11)
        for v in captured[3]:
            duration(v)
    require(item["outputs"]==dict.fromkeys(ALL,item["case"]["output_sha"]))
    require(set(item["graphs_us"])==set(ALL) and len(item["transfer_us"])==5)
    for times in list(item["graphs_us"].values())+item["transfer_us"]:
        require(len(times)==2 and all(duration(v)>0 for v in times))
    return {p:median(t[3][t[2].index(p)] for t in item["blocks"] if t[0]=="select") for p in NAMES}


def observe(cases,stage,item):
    for label in ("before","after"):
        cases.append(dict(stage=stage,cid=item["case"]["cid"],sample=label,**item[label]))


def load_device(root,phase,tables,perf,feat,chosen,telemetry,deep):
    meta,model=deployment(phase,root)
    records=[]
    blocks=0
    for spec in c.specs(phase):
        group,seed,h,kind=spec
        resource=meta["modules"][str(h)]["resources"]
        data=c.read_group(c.path_for(root,phase,group))
        inputs=d.corpus(tables,spec) if deep else [(None,None)]*len(data)
        for item,cell,(check,arrays) in zip(data,d.cells(group,kind),inputs,strict=True):
            r=item["case"]
            cid,arm,n=cell
            require((cid,group,seed,h,kind,n,arm)==tuple(r[k] for k in ("cid","group","seed","h","kind","n","arm")))
            z=item["features"]
            require(hash_obj(z)==r["trace_sha"])
            partial_hash=hash_obj([{k:v for k,v in f.items() if k not in d.HIDDEN} for f in z])
            require(partial_hash==r["intrinsic_sha"]==data[0]["case"]["intrinsic_sha"])
            require(r["prefix_sha"]==data[0]["case"]["prefix_sha"] and r["table_sha"]==data[0]["case"]["table_sha"])
            require([f["plan"] for f in z]==NAMES and all(f["geometry"]==f["arithmetic"] for f in z))
            probe=verify_block(item,phase)
            blocks+=len(item["blocks"])*len(ALL)
            if deep:
                require(all(r[k]==v for k,v in check.items()),"corpus",cid)
                x=arrays[0]
                require(r["period"]==d.periodic(x))
                f,_,_=d.features(x,h,resource,meta["info"])
                require(f==z,"trace",cid)
                require(d.choose(x,h,z,model,probe)==item["decisions"],"policy",cid)
            observe(telemetry,phase,item)
            decisions={}
            eval_times=c.median_map(item,"eval")
            for entry,arm_key in zip(item["decisions"],d.arms(model),strict=True):
                b,method=arm_key
                require((entry["probes"],entry["method"])==arm_key)
                options=entry["shortlist"].split()
                require(len(options)==len(set(options))==(b or 1) and set(options)<=set(NAMES))
                require(d.pick(options,probe)==entry["chosen"])
                decisions[arm_key]=entry["chosen"]
                chosen.append(dict(phase=phase,cid=cid,**entry,eval_us=eval_times[entry["chosen"]]))
            key=dict(phase=phase,cid=cid)
            for f in z:
                p=f["plan"]
                feat.append(dict(**key,**f,select_us=probe[p],eval_us=eval_times[p]))
            oracle=min(eval_times[p] for p in NAMES)
            fastest=" ".join(p for p in NAMES if eval_times[p]==oracle)
            record0=dict(phase=phase,**r,**eval_times,fastest=fastest,oracle_us=oracle,
                 trace_us=item["trace_us"],setup_us=item["setup_us"],all_orders_us=item["all_orders_us"],
                 h2d_us=median(v[0] for v in item["transfer_us"]),d2h_us=median(v[1] for v in item["transfer_us"]))
            perf.append(record0)
            records.append(dict(**record0,decision=decisions))
    return records,blocks,model,meta


def verify_wall(root,ref,telemetry):
    meta,model=deployment("wall",root)
    expected={r["cid"]:r for r in ref if d.primary(r["h"],r["kind"],r["arm"])}
    require(len(expected)==320)
    actual=unique(c.raw(root,"wall"),lambda r:r["case"]["cid"])
    require(set(actual)==set(expected))
    wallrows=[]
    for cid,item in actual.items():
        refrow=expected[cid]
        require(all(refrow[k]==v for k,v in item["case"].items()))
        observe(telemetry,"wall",item)
        entries=defaultdict(list)
        orders=((i,j,b,m) for i in range(d.ROLLS) for j,(b,m) in enumerate(d.wall_order(cid,i,model)))
        for r,(i,j,b,m) in zip(item["runs"],orders,strict=True):
            require((i,j,b,m)==(r["rep"],r["slot"],r["probes"],r["method"]))
            require(r["checked_outputs"]==refrow["n"]*d.WALL)
            short=r["shortlist"]
            require(len(short)==len(set(short))==(b or 1) and set(short)<=set(NAMES))
            require(short==refrow["lists"][b,m])
            logs=r["calibration"]
            require(len(logs)==(8 if b else 0))
            if b:
                z={p:[] for p in short}
                for trial,((order,times),planned) in enumerate(zip(logs,d.wall_schedule(cid,i,j,short),strict=True)):
                    require(order==planned)
                    for p,t in zip(order,times,strict=True):
                        duration(t)
                        if trial>=3:
                            z[p].append(t)
                require(r["chosen"]==min(short,key=lambda p:median(z[p])))
            else:
                require(r["chosen"]==short[0])
            require(sum(r[k+"_ns"] for k in ("allocation","ranking","selection","graph","service"))==r["total_ns"])
            require(min(r[k+"_ns"] for k in ("allocation","ranking","selection","graph","service"))>=0)
            entries[b,m].append(r)
            wallrows.append(dict(cid=cid,**{k:v for k,v in r.items() if k not in ("shortlist","calibration")},
                                 shortlist=" ".join(short)))
        refrow["wall"]=entries
    return list(expected.values()),wallrows,meta


def summaries(confirmation,best,metrics,folder):
    per=[]
    endpoint=[]
    effects=[]
    for h in d.DEPTHS:
        for arm in ("nested","tiled"):
            for pattern in ("target",*d.KINDS):
                part=[r for r in confirmation if r["h"]==h and r["arm"] in ("both",arm) and
                      (r["kind"]==pattern or (pattern=="target" and r["kind"]!="uniform"))]
                key=dict(h=h,arm=arm,pattern=pattern)
                effects.append(dict(**key,**a.effect(part)))
                if h==8 and arm=="tiled" and pattern=="target":
                    endpoint=a.endpoint(part)
                for n in d.SIZES:
                    subset=[r for r in part if r["n"]==n]
                    m,l,u=a.ratio(subset,lambda r:r["packed"],lambda r:r["g256"])
                    row=dict(**key,n=n,count=len(subset),ratio=m,lo=l,hi=u)
                    for p in SIMPLE:
                        row[p+"_us"]=median(v[p] for v in subset)
                        row[p+"_wins"]=sum(v[p]==min(v[i] for i in SIMPLE) for v in subset)
                        row[p+"_ten"]=sum(v[p]==v["oracle_us"] for v in subset)
                    per.append(row)
    records=[]
    target=[r for r in confirmation if d.primary(r["h"],r["kind"],r["arm"])]
    for group,sub in (("primary",target),("unique",confirmation),
                      ("nested8",[r for r in confirmation if r["h"]==8 and r["kind"]!="uniform" and r["arm"]!="tiled"])):
        records.extend(a.performance(sub,metrics,best,group))
    save(folder/"policies.csv",records)
    save(folder/"effects.csv",effects)
    save(folder/"endpoint.csv",endpoint)
    save(folder/"sizes.csv",per)
    return next(r for r in effects if (r["h"],r["arm"],r["pattern"])==(8,"tiled","target"))


def clocks(obs):
    result={}
    for phase in sorted({r["stage"] for r in obs}):
        result[phase]={}
        for key in ("ac","sm_mhz","memory_mhz","power_mw","temperature_c","pstate"):
            vals=[r[key] for r in obs if r["stage"]==phase and r.get(key) is not None]
            if vals:
                v=np.quantile(vals,[0,.05,.5,.95,1])
                result[phase][key]=list(map(float,v))
    return result


def variability(perf,feat,chosen):
    lookup={r["cid"]:r for r in perf}
    labels=defaultdict(lambda:defaultdict(set))
    cases=Counter()
    for f in feat:
        r=lookup[f["cid"]]
        id0=r["group"],f["plan"]
        cases[id0]+=1
        for field in ("geometry","arithmetic","hardware","l1_proxy"):
            labels[id0][field].add(f[field])
    for row in chosen:
        if not row["probes"]:
            r=lookup[row["cid"]]
            labels[r["group"],"choice:"+row["method"]]["chosen"].add(row["chosen"])
    counts=Counter()
    for (g,p),values in labels.items():
        counts[p,"groups"]+=1
        for name,x in values.items():
            counts[p,name]+=len(x)>1
    return [dict(item=p,groups=counts[p,"groups"],
                 **{k:counts[p,k] for k in ("geometry","arithmetic","hardware","l1_proxy","chosen")})
            for p in sorted(set(x for x,_ in counts))]


def export(folder,root,deep=True,include_wall=True):
    files=check_base()
    with np.load(MODEL,allow_pickle=False) as b:
        tables=dict(b)
    perf,feat,chosen,obs=[],[],[],[]
    stage={}
    pts=[]
    prior=None
    for phase in ("fit","validation","confirm"):
        data,n,model,meta=load_device(root,phase,tables,perf,feat,chosen,obs,deep)
        if prior:
            require(datetime.fromisoformat(meta["start_utc"])>datetime.fromisoformat(prior))
        prior=read(root/phase/"complete.json")["end_utc"]
        stage[phase]=dict(cases=len(data),checked_graphs=n,initial_us=meta["initialize_us"],
                          compile_ms={k:v["compile_ms"] for k,v in meta["modules"].items()})
        if phase=="confirm":
            pts=data
        print("Device records checked",phase,len(data),n,flush=True)
    require(len({r["cid"] for r in perf})==len(perf)==3300)
    require(len(pts)==2400)
    groups=defaultdict(dict)
    for r in chosen:
        groups[r["cid"]][r["probes"],r["method"]]=r["shortlist"].split()
    for r in pts:
        r["lists"]=groups[r["cid"]]
    save(folder/"cases.csv",perf)
    save(folder/"features.csv",feat)
    save(folder/"choices.csv",chosen)
    save(folder/"variability.csv",variability(perf,feat,chosen))
    result=summaries(pts,model["best"],d.arms(model),folder)
    if include_wall:
        wall,arm_data,meta=verify_wall(root,pts,obs)
        require(datetime.fromisoformat(meta["start_utc"])>datetime.fromisoformat(prior))
        cc=meta["modules"]["8"]["compile_ms"]*1000
        save(folder/"wall_runs.csv",arm_data)
        save(folder/"wall_summary.csv",a.wall_compare(wall,d.arms(model,True),model["best"],cc))
        stage["wall"]=dict(cases=len(wall),invocations=len(arm_data),batches=d.WALL*len(arm_data),
            outputs=sum(r["checked_outputs"] for r in arm_data),compile_us=cc,initial_us=meta["initialize_us"])
        print("Wall records checked",stage["wall"],flush=True)
    save(folder/"telemetry.csv",obs)
    record(folder/"summary.json",dict(base_files=files,phases=stage,primary=result,conventional=model["best"],
           clocks_percentiles_0_5_50_95_100=clocks(obs),equal_prices=len(feat),
           plan_graph_outputs=sum(r["n"]*(28 if r["phase"]=="validation" else 23)*11 for r in perf),
           warmed_rows=len(feat),triggered_arithmetic_comparison=False))
    print("Primary interaction",result,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",type=Path,default=HERE/"raw")
    parser.add_argument("--out",type=Path)
    parser.add_argument("--blocks-only",action="store_true",help="Analyze the device stage only, without wall tests")
    parser.add_argument("--quick",action="store_true",help="Skip CPU regeneration of queries, traces and shortlists")
    args=parser.parse_args()
    calc=partial(export,root=args.raw,deep=not args.quick,include_wall=not args.blocks_only)
    if args.out:
        args.out.mkdir(exist_ok=False,parents=True)
        calc(args.out)
    else:
        require(not args.blocks_only)
        use_temp(calc,HERE/"results/engineering")
