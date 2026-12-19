"""Independent stdlib audit of archive and confirmation endpoints, plus a hindsight bound."""
from collections import defaultdict
from decimal import Decimal as D,localcontext
import gzip
import json
from math import prod
from random import Random
from statistics import median
from support import HERE,BASE,read,record,rows,save,require,compare_or_write

PACKED="packed g64 g256 two_near two_far memo_near memo_far tile8 tile32 tile64".split()
SIZES=(8192,16384,32768,65536,131072)
RESULT=HERE/"results"


def archive():
    # Independent join. Use the original exact/remaining winner strings and trial index.
    signs={(r["panel"],r["case"]):r for r in rows(BASE/"unrestricted/results/signs.csv")
           if r["mode"]=="price"}
    old=changed=improved=opened=0
    ratios=[]
    for panel in ("confirm_small","confirm_large"):
        field={}
        for r in rows(BASE/"planning/results"/panel/"events.csv"):
            key=r["case"],r["plan"],int(r["trial"])
            require(key not in field)
            field[key]=D(r["us"])
        require(len(field)==48*11*20)
        for k in range(48):
            s=signs[panel,str(k)]
            t={name:sorted(field[str(k),name,i] for i in range(5,20))[7] for name in PACKED}
            a=t[s["old_winner"]]
            b=a
            if s["remaining"]=="g64 g256":
                b=min(t["g64"],t["g256"])
                opened+=1
            ratios.append(a/b)
            old+=20*a<=21*min(t.values())
            improved+=20*b<=21*min(t.values())
            changed+=a!=b
    gain=(prod(ratios).ln()/96).exp()
    require((opened,old,improved,changed)==(8,63,64,2))
    require(abs(gain-D(str(read(RESULT/"archive/summary.json")["gain"])))<D("1e-14"))
    return dict(exact_within=old,hindsight_within=improved,gain=f"{gain:.14f}",changed=changed,open=opened)


def raw():
    values={}
    seen=set()
    for path in sorted((HERE/"raw/confirm").glob("group*.json.gz")):
        items=json.loads(gzip.decompress(path.read_bytes()),parse_float=D)
        for entry in items:
            r=entry["case"]
            if r["h"]!=8 or (r["kind"],r["arm"]) not in (("pairs","tiled"),("repeat256","both")):
                continue
            unique=r["seed"],r["kind"],r["n"]
            require(unique not in values)
            t=defaultdict(dict)
            for stage,block,plans,obs in entry["blocks"]:
                if stage!="eval":
                    continue
                require(len(plans)==len(obs)==11 and set(plans)=={"byte",*PACKED})
                for plan,v in zip(plans,obs):
                    require(v>0 and block not in t[plan])
                    t[plan][block]=v
            require(all(set(x)==set(range(15)) for x in t.values()))
            med={name:sorted(t[name].values())[7] for name in PACKED}
            fitted=next(s["chosen"] for s in entry["decisions"] if not s["probes"] and s["method"]=="period")
            values[unique]=(med,r["prefix_sha"],fitted)
            seen.add(r["seed"])
    require(len(values)==320 and seen==set(range(61001,61033)))
    return values


def avg(v):
    return sum(v)/len(v)


def run(out):
    with localcontext() as ctx:
        ctx.prec=45
        v=raw()
        profile=[]
        effects=[]
        summary=read(RESULT/"engineering/summary.json")["primary"]
        for seed in range(61001,61033):
            z=[]
            for kind in ("pairs","repeat256"):
                group=[v[seed,kind,n] for n in SIZES]
                require(len(set(p for _,p,_ in group))==1)
                values=[t for t,_,_ in group]
                # Exact minimization over all ten single actions on this five-size panel.
                ratio={p:prod(t[p]/min(t.values()) for t in values) for p in PACKED}
                best=min(PACKED,key=ratio.get)
                base=ratio[best].ln()/5
                fitted=avg([(t[p]/min(t.values())).ln() for t,_,p in group])
                z.append([(t["packed"]/t["g256"]).ln() for t in values])
                profile.append(dict(seed=seed,pattern=kind,best_invariant=best,
                          best_invariant_slowdown=f"{base.exp():.12f}",fitted_slowdown=f"{fitted.exp():.12f}",
                          distinct_fit=len({p for _,_,p in group}),gap=f"{(base-fitted).exp():.12f}"))
            ratios=[avg(pair) for pair in zip(*z)]
            effects.append(dict(seed=seed,**{f"n{n}":f"{h.exp():.12f}" for n,h in zip(SIZES,ratios)},
                            factor=f"{(ratios[-1]-ratios[0]).exp():.12f}",log_effect=ratios[-1]-ratios[0]))
        logs=[e.pop("log_effect") for e in effects]
        result=avg(logs).exp()
        require(abs(result-D(str(summary["interaction"])))<D("1e-14"))
        # A separate generator, quantile implementation and resampling seed.
        rng=Random(915151)
        samples=sorted(avg([logs[rng.randrange(32)] for _ in range(32)]) for _ in range(50000))
        def percentile(p):
            ind=(len(samples)-1)*D(p)
            a=int(ind)
            return (samples[a]+(ind-a)*(samples[a+1]-samples[a])).exp()
        low,high=percentile(".025"),percentile(".975")
        require(low>D("1.03") and abs(low-D(str(summary["lo"])))<D(".002")
                and abs(high-D(str(summary["hi"])))<D(".002"))
        def gm(col):
            return f"{avg([D(x[col]).ln() for x in profile]).exp():.12f}"
        res=dict(archive=archive(),confirmation=dict(primary=f"{result:.14f}",
           separate_bootstrap=[f"{low:.12f}",f"{high:.12f}"],draws=50000,resampling_seed=915151,
           median_seed_factor=f"{median(logs).exp():.12f}",seed_count=len(logs),cases=len(v)),
           descriptive_only=dict(groups=len(profile),best_prefix_only=gm("best_invariant_slowdown"),
           fitted=gm("fitted_slowdown"),prefix_over_fitted=gm("gap"),
           groups_fitted_beats_hindsight=sum(D(r["gap"])>1 for r in profile)))
        save(out/"seed_effects.csv",effects)
        save(out/"prefix.csv",profile)
        record(out/"summary.json",res)
        print(res,flush=True)


if __name__=="__main__":
    compare_or_write(run,RESULT/"independent")
