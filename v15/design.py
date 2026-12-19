"""Frozen V15 design. Run with Python -B from any working directory."""
from itertools import product
import math
from statistics import median
import numpy as np
from support import HERE,BASE,NAMES,SIMPLE,ALL,MODEL,sha,hash_obj,require,rows
import cases
import policy
from screening import guard

FOLD={"fit":list(range(51001,51009)),"validation":list(range(52001,52005)),
      "confirm":list(range(61001,61033))}
SEEDS=sum(FOLD.values(),[])
DEPTHS=(7,8,9)
KINDS=("pairs","repeat256","uniform")
SIZES=(8192,16384,32768,65536,131072)
SAMPLE=2048
Q=1<<26
REPS=32
WALL=64
ROLLS=3
BOOTS=20000
BOOTSEED=15072026
THRESHOLD=1.03
CONTROLS=["fixed64","fixed128","fixed256","size","guard","hardware","hn","period"]
PRICED=["price","combined"]
BUDGET=(0,3)
HIDDEN=("l1_proxy","hardware")
require(policy.SAMPLE==SAMPLE and cases.NAMES==NAMES and len(SEEDS)==len(set(SEEDS)))
require([(p,b,q,r) for p,b,q,r in cases.MENU if p in SIMPLE]==
        [("packed",128,1,0),("g64",64,1,0),("g256",256,1,0)])


def rng(key,*row):
    return np.random.default_rng([150019,key,*map(int,row)])


def groups(phase):
    specs=list(product(FOLD[phase],DEPTHS,KINDS))
    for i in rng(1,list(FOLD).index(phase)).permutation(len(specs)):
        seed,h,kind=specs[i]
        group=SEEDS.index(seed)*9+(h-7)*3+KINDS.index(kind)
        yield group,seed,h,kind


def cells(group,kind):
    forms=["both"] if kind=="repeat256" else ["nested","tiled"]
    variants=list(product(forms,SIZES))
    for i in rng(2,group).permutation(len(variants)):
        arm,n=variants[i]
        yield 10*group+int(i),arm,n


def primary(h,kind,arm):
    return h==8 and kind!="uniform" and arm in ("both","tiled")


def permutations(cid,phase):
    # Calibration is exclusively a development block. No fit ever sees an eval row.
    spec=[("warm",3),("select",5)]
    if phase=="validation":
        spec.append(("calibrate",5))
    spec.append(("eval",15))
    for j,(label,repeat) in enumerate(spec):
        r=rng(3,cid,j)
        for trial in range(repeat):
            yield label,trial,[ALL[z] for z in r.permutation(len(ALL))]


def reference(x,f,h):
    # Explicit signed int64 gathers, in a different order from the CUDA implementation.
    d=1<<h
    def multiply(i,j):
        z=np.ones(len(x),np.int64)
        for digit in (2,1,0):
            a=(x[:,i]//d**digit)%d
            b=(x[:,j]//d**digit)%d
            z*=f[digit,a,b]
        return z
    exact=2*multiply(1,3)*multiply(0,2)-multiply(1,2)*multiply(0,3)
    require(int(np.abs(exact).max())<=2*15**6)
    return (exact%Q).astype(np.int32)


def corpus(model,spec):
    group,seed,h,kind=spec
    full,f,packed,truth=cases.prepare(model,h,max(SIZES),kind,seed)
    require(np.array_equal(packed&15,f[:,:,::2]) and np.array_equal(packed>>4,f[:,:,1::2]))
    prefix=full[:SAMPLE]
    prefix_sha=cases.sha(prefix)
    tf=cases.sha(f)
    rep=cases.sha(packed)
    for cid,arm,n in cells(group,kind):
        if arm=="nested":
            x=full[:n]
            y=truth[:n]
        else:
            x=np.tile(prefix,(n//SAMPLE,1))
            y=np.tile(truth[:SAMPLE],n//SAMPLE)
            require(np.array_equal(x,full[:n])==(arm=="both"),"unexpected tail",cid)
            require(np.array_equal(x.reshape(-1,SAMPLE,4),np.broadcast_to(prefix,(n//SAMPLE,SAMPLE,4))))
        require(x.flags.c_contiguous and x.shape==(n,4) and y.shape==(n,))
        require(cases.sha(x[:SAMPLE])==prefix_sha)
        require(np.array_equal(reference(x,f,h),y),cid)
        r=dict(cid=cid,group=group,seed=seed,h=h,kind=kind,arm=arm,n=n,
               prefix_sha=prefix_sha,input_sha=cases.sha(x),table_sha=tf,packed_sha=rep,output_sha=cases.sha(y))
        yield r,(x,f,packed,y)


def features(x,h,resource,info):
    feats=policy.trace(x,h,resource,info)
    require([r["plan"] for r in feats]==NAMES)
    require(all(r["geometry"]==r["arithmetic"] and r["sample"]==SAMPLE for r in feats))
    direct=[r for r in feats if r["plan"] in SIMPLE]
    require(len(direct)==3)
    for field in ("evals","query_sectors","output_sectors","lookup_sectors","table_footprint"):
        require(len({r[field] for r in direct})==1,field)
    immutable=[{k:v for k,v in r.items() if k not in HIDDEN} for r in feats]
    return feats,hash_obj(immutable),hash_obj(feats)


def key(h,n,period=None):
    return f"{h}/{n}"+("" if period is None else f"/{int(period)}")


def periodic(x):
    return bool(np.array_equal(x[256:SAMPLE],x[:SAMPLE-256]))


def eligible(budget,fitted):
    start=CONTROLS[:]
    if not fitted:
        start=start[:-2]
    return [p for p in start if budget==0 or not p.startswith("fixed")]


def ordered(values):
    return sorted(NAMES,key=values.__getitem__)


def norm(v):
    m=median(v.values())
    return {p:z/m for p,z in v.items()}


def ordinal(names):
    seq=names+[p for p in NAMES if p not in names]
    require(len(seq)==len(set(seq))==10)
    return {p:1+i/100 for i,p in enumerate(seq)}


def rule(which,x,h,feats,model):
    if which.startswith("fixed"):
        return ordinal([{"fixed64":"g64","fixed128":"packed","fixed256":"g256"}[which]])
    if which=="size":
        return ordinal(["packed","g256","g64"] if len(x)<=32768 else ["g256","packed","g64"])
    if which=="guard":
        return ordinal(guard(x))
    if which in ("hn","period"):
        k=key(h,len(x),periodic(x) if which=="period" else None)
        return norm(model["cost"][k])
    def col(k):
        return norm({r["plan"]:float(r[k]) for r in feats})
    if which=="hardware":
        return col("hardware")
    if which=="price":
        return col("arithmetic")
    if which=="combined":
        a,b=col("hardware"),col("arithmetic")
        return {p:a[p]+b[p] for p in NAMES}
    raise ValueError(which)


def values(which,budget,x,h,feats,model):
    if which in ("plus","rankplus","euclidean"):
        best=model["best"][str(budget)]
        base=rule(best,x,h,feats,model)
        price=norm({r["plan"]:r["geometry" if which=="euclidean" else "arithmetic"] for r in feats})
        if which=="rankplus":
            u,v=ordered(base),ordered(price)
            return {p:(u.index(p)+v.index(p),u.index(p)) for p in NAMES}
        return {p:base[p]+price[p] for p in NAMES}
    return rule(which,x,h,feats,model)


def arms(model,wall=False):
    result=[]
    for b in BUDGET:
        group=eligible(b,bool(model))+PRICED
        if "best" in model:
            group+=["plus"] if wall else ["plus","rankplus","euclidean"]
        result.extend((b,p) for p in group)
    return result


def take(which,budget,x,h,feats,model):
    return ordered(values(which,budget,x,h,feats,model))[:budget or 1]


def pick(shortlist,probe):
    return shortlist[0] if len(shortlist)==1 else min(shortlist,key=lambda p:probe[p])


def choose(x,h,feats,model,probe):
    choices=[]
    for b,method in arms(model):
        shortlist=take(method,b,x,h,feats,model)
        chosen=pick(shortlist,probe)
        choices.append(dict(probes=b,method=method,shortlist=" ".join(shortlist),chosen=chosen))
    if "best" in model:
        for b in BUDGET:
            select={r["method"]:(r["shortlist"],r["chosen"]) for r in choices if r["probes"]==b}
            require(select["plus"]==select["euclidean"])
    for which in PRICED+["hardware"]:
        require(ordered(rule(which,x,h,feats,model))==policy.proposals(feats,0)[
            "arithmetic" if which=="price" else which])
    return choices


def training_cost(cells):
    groups={}
    for r,probes in cells:
        best=min(probes[p] for p in NAMES)
        z=[math.log(probes[p]/best) for p in NAMES]
        for flag in (None,r["period"]):
            groups.setdefault(key(r["h"],r["n"],flag),[]).append(z)
    require(len(groups)==45)
    return {k:{p:math.exp(math.fsum(row[i] for row in items)/len(items))
               for i,p in enumerate(NAMES)} for k,items in groups.items()}


def validation_score(cells):
    logs={}
    for choices,t in cells:
        minimum=min(t[p] for p in NAMES)
        for r in choices:
            b,name=r["probes"],r["method"]
            if name in eligible(b,True):
                logs.setdefault((b,name),[]).append(math.log(t[r["chosen"]]/minimum))
    scores={str(b):{name:math.exp(math.fsum(logs[b,name])/len(logs[b,name]))
                    for name in eligible(b,True)} for b in BUDGET}
    return scores,{k:min(v,key=v.get) for k,v in scores.items()}


def wall_order(cid,rep,model):
    methods=arms(model,wall=True)
    return [methods[i] for i in rng(5,cid,rep).permutation(len(methods))]


def wall_schedule(cid,rep,slot,short):
    r=rng(6,cid,rep,slot)
    for _ in range(8):
        yield [short[i] for i in r.permutation(len(short))]
