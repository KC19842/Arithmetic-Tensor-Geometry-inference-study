"""Preregistered estimands. All functions take paired case records and retain whole seeds."""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
from math import comb,exp,log
from statistics import median
import numpy as np
from support import NAMES,SIMPLE,require
from design import FOLD,BOOTSEED,BOOTS,THRESHOLD,SIZES,BUDGET,primary

SEEDS=FOLD["confirm"]


@lru_cache(None)
def draws():
    idx=np.random.default_rng(BOOTSEED).integers(0,len(SEEDS),size=(BOOTS,len(SEEDS)))
    return np.array([np.bincount(x,minlength=len(SEEDS)) for x in idx],dtype=float)/len(SEEDS)


def by_seed(rows,fun):
    z=defaultdict(list)
    for r in rows:
        z[r["seed"]].append(fun(r))
    require(set(z)==set(SEEDS) and len({len(a) for a in z.values()})==1,"unbalanced cells")
    return np.array([np.mean(z[k]) for k in SEEDS])


def interval(a,alpha=.05,logged=True):
    require(a.shape==(len(SEEDS),))
    low,high=np.quantile(draws()@a,[alpha/2,1-alpha/2])
    values=np.array([np.mean(a),low,high])
    return tuple(float(t) for t in (np.exp(values) if logged else values))


def ratio(rows,top,bottom,alpha=.05):
    return interval(by_seed(rows,lambda r:log(top(r)/bottom(r))),alpha)


def effect(rows):
    def column(n):
        return by_seed([r for r in rows if r["n"]==n],lambda r:log(r["packed"]/r["g256"]))
    small,big=column(min(SIZES)),column(max(SIZES))
    z=big-small
    e=interval(z)
    s,b=interval(small,.025),interval(big,.025)
    positive=sum(int(v>0) for v in z)
    neg=sum(int(v<0) for v in z)
    n=positive+neg
    p=min(1,2*sum(comb(n,j) for j in range(min(positive,neg)+1))/2**n)
    leave=np.exp((z.sum()-z)/(len(z)-1))
    return dict(interaction=e[0],lo=e[1],hi=e[2],small=s[0],small_lo=s[1],small_hi=s[2],
                large=b[0],large_lo=b[1],large_hi=b[2],interaction_pass=e[1]>THRESHOLD,
                crossover=s[2]<1 and b[1]>1,positive_seeds=positive,negative_seeds=neg,
                sign_p=p,loo_min=float(leave.min()),loo_max=float(leave.max()))


def endpoint(rows):
    out=[]
    for n in (min(SIZES),max(SIZES)):
        part=[r for r in rows if r["n"]==n]
        for a,b in combinations(SIMPLE,2):
            m,l,h=ratio(part,lambda r:r[a],lambda r:r[b],.05/6)
            out.append(dict(n=n,first=a,second=b,ratio=m,lo=l,hi=h))
    return out


def performance(rows,metrics,best,cohort):
    # The descriptive oracle is never exposed to a chooser.
    summary=[]
    for probes,name in metrics:
        def relative(r):
            return r[r["decision"][probes,name]]/min(r[p] for p in NAMES)
        def relative_base(r):
            return r[r["decision"][probes,best[str(probes)]]]/r[r["decision"][probes,name]]
        rel=by_seed(rows,lambda r:log(relative(r)))
        v,l,h=interval(rel)
        a,b,c=interval(by_seed(rows,lambda r:float(relative(r)<=1.05)),logged=False)
        g,m,u=interval(by_seed(rows,lambda r:log(relative_base(r))))
        worst=max(rows,key=relative)
        cnt=Counter(r["decision"][probes,name] for r in rows)
        summary.append(dict(cohort=cohort,probes=probes,method=name,cases=len(rows),relative=v,lo=l,hi=h,
            within_5=a,within_lo=b,within_hi=c,worst=relative(worst),worst_cid=worst["cid"],
            reference=best[str(probes)],ref_over_policy=g,gain_lo=m,gain_hi=u,
            changed=sum(r["decision"][probes,name]!=r["decision"][probes,best[str(probes)]] for r in rows),
            choices=" ".join(f"{p}={cnt[p]}" for p in NAMES if cnt[p])))
    return summary


def wall_compare(rows,metrics,best,compile_us):
    out=[]
    for b,name in metrics:
        def statistic(r,m,k="total_ns"):
            return median(i[k] for i in r["wall"][b,m])/1000
        base=best[str(b)]
        a,b0,c=ratio(rows,lambda r:statistic(r,base),lambda r:statistic(r,name))
        a2,b2,c2=ratio(rows,lambda r:compile_us+statistic(r,base),lambda r:compile_us+statistic(r,name))
        out.append(dict(probes=b,method=name,cases=len(rows),reference=base,
                ref_over_policy=a,lo=b0,hi=c,compile_plus_ratio=a2,compile_lo=b2,compile_hi=c2,
                worst_vs_ref=max(statistic(r,name)/statistic(r,base) for r in rows),
                **{k+"_us":median(statistic(r,name,k+"_ns") for r in rows)
                   for k in ("allocation","ranking","selection","graph","service","total")}))
    return out
