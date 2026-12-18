"""Check the before-compilation experiment, including all selected and rejected candidates."""
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import defaultdict
import argparse
import json
from live import (jobs,profile,shortlist,names_in,POLICIES,ORDER,NAMES,SELECTION)
from cases import ROOT, prepare, sha, read, np, save_csv, TRIALS, MENU
from report import mean_ratio


def run(src,folder,out):
    meta=profile(src)
    programs=json.loads((folder/"compiler.json").read_text(encoding="utf8"))
    startup=read(folder/"startup.csv")
    calibration=read(folder/"calibration.csv")
    events=read(folder/"evaluation.csv")
    checks=read(folder/"checks.csv")
    tasks=jobs()
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    rng=np.random.default_rng(ORDER)
    data={}
    for r in calibration:
        key=int(r["case"]),r["method"],r["plan"]
        assert key not in data
        sample=[float(r[f"us{i}"]) for i in range(SELECTION)]
        assert min(sample)>0 and np.isfinite(sample).all()
        data[key]=np.median(sample)
    check={(int(v["case"]),v["plan"]):v for v in checks}
    assert len(check)==len(checks)==len(tasks)*len(MENU)
    rows=[]
    eidx=sidx=0
    for k in rng.permutation(len(tasks)):
        h,n,kind,seed=tasks[k]
        x,table,_,result=prepare(model,*tasks[k])
        hashes=sha(x),sha(table),sha(result)
        raw=defaultdict(list)
        schedule=np.random.default_rng(2000+int(k))
        for trial in range(-3,TRIALS):
            for position,name in enumerate(schedule.permutation([v[0] for v in MENU])):
                if trial<0:
                    continue
                e=events[eidx]
                eidx+=1
                assert (int(e["case"]),int(e["trial"]),int(e["pos"]),e["plan"])==(k,trial,position,name)
                if trial>=SELECTION:
                    raw[name].append((float(e["us"]),float(e["host_us"])))
        gpu={p:float(np.median(np.asarray(v)[:,0])) for p,v in raw.items()}
        assert min(gpu.values())>0
        best=min(gpu[p] for p in NAMES)
        winners={p for p in NAMES if gpu[p]==best}
        near={p for p in NAMES if gpu[p]<=1.05*best}
        for name in raw:
            c=check[k,name]
            assert (c["input_hash"],c["table_hash"],c["output_hash"])==hashes
        assert shortlist(x,h,"geometry",seed,meta)==shortlist(x,h,"arithmetic",seed,meta)
        for slot,method in enumerate(rng.permutation(POLICIES)):
            entry=startup[sidx]
            sidx+=1
            assert (int(entry["case"]),int(entry["slot"]),entry["method"])==(k,slot,method)
            choices=shortlist(x,h,method,seed,meta)
            assert entry["choices"].split()==choices
            if len(choices)>1:
                values={p:data.pop((k,method,p)) for p in choices}
                selected=min(values,key=values.get)
            else:
                selected=choices[0]
            assert selected==entry["selected"] and entry["output_sha"]==hashes[2]
            syms={("full"+str(h) if p=="byte" else "packed"+str(h)
                    if p in ("packed","g64","g256") else p) for p in choices}
            assert names_in(programs[entry["log_key"]])==sorted(syms)
            assert len(syms)==int(entry["entries"])
            charge=float(entry["total_us"])
            partial=[float(entry[z]) for z in ("ranking_us","jit_load_us","tune_execute_us")]
            assert min(partial)>=0 and abs(charge-sum(partial))<1e-5
            kept=set(choices)
            rows.append(dict(case=k,h=h,kind=kind,seed=seed,method=method,chosen=selected,
                       symbols=len(syms),candidates=len(choices),best_us=best,
                       selected_us=gpu[selected],packed_us=gpu["packed"],startup_us=charge,
                       ranking_us=partial[0],compile_load_us=partial[1],tune_first_us=partial[2],
                       all_best_lost=int(not winners&kept),all_near_lost=int(not near&kept),
                       within5=int(selected in near)))
    assert sidx==len(startup) and eidx==len(events) and not data
    out.mkdir(exist_ok=True,parents=True)
    save_csv(out/"decisions.csv",rows)
    summary=[]
    for method in POLICIES:
        records=sorted((r for r in rows if r["method"]==method),key=lambda x:x["case"])
        item=dict(method=method,cases=len(records))
        for key in ("candidates","symbols","ranking_us","compile_load_us","tune_first_us","startup_us"):
            item[key]=round(float(np.median([r[key] for r in records])),3)
        for key in ("all_best_lost","all_near_lost","within5"):
            item[key]=sum(r[key] for r in records) if method!="byte" else ""
        item["vs_oracle"]=round(mean_ratio([r["selected_us"]/r["best_us"] for r in records]),6)
        for other in ("packed","tune10","prior5","guard"):
            ref=sorted((r for r in rows if r["method"]==other),key=lambda x:x["case"])
            for runs in (1,10000,1000000):
                val=[(v["startup_us"]+(runs-1)*v["selected_us"])/
                     (r["startup_us"]+(runs-1)*r["selected_us"]) for r,v in zip(records,ref,strict=True)]
                item[f"{other}_over_{runs}"]=round(mean_ratio(val),6)
        summary.append(item)
    save_csv(out/"summary.csv",summary)
    print(len(rows),"live startups,",len(events),"evaluation timings,",len(programs),"distinct symbol sets")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--src",type=Path,default=ROOT/"planning/results")
    p.add_argument("--folder",type=Path)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        src=a.folder or a.src/"live"
        with TemporaryDirectory() as tmp:
            run(a.src,src,Path(tmp))
            for f in Path(tmp).glob("*.csv"):
                assert f.read_bytes()==(src/f.name).read_bytes(),f
    else:
        dst=a.folder or ROOT/"rerun/live"
        run(a.src,dst,dst)
