"""Exact search, reconstruction and ten-plan comparisons for V6-style queries."""
from itertools import product
from collections import Counter
from math import prod
from prices13 import (enclose,compare,best,physical,ROOT,UNIT,save,rounded,micro,
                       NAMES,MODES,Q)
from trace_inputs import np,walk,capture,load
from cases import sha,score

R=[physical(16,h) for h in (1,3,5,7)]
G=physical(16,4)
BASE=tuple(48*(512*sum(r[i] for r in R)-2048*G[1-i]) for i in (0,1))
SHIFT=R[3][0]-G[1],R[3][1]-G[0]
COSTS=[tuple(24*(x-(2*k+1)*(UNIT//16)) for x in r) for k,r in enumerate(R)]
TOL=UNIT//10**7
PAD=UNIT//100000+1


def gap(t):
    return tuple(BASE[k]-sum(n*r[1-k] for n,r in zip(t,COSTS)) for k in (0,1))


def adjusted(g):
    return g[0]-SHIFT[1]-TOL,g[1]-SHIFT[0]+TOL


def points(out):
    """Visit every admissible integer endpoint histogram, independent of lane choices."""
    events=[]
    closest=[1000*UNIT]*2
    counts=[Counter() for _ in range(65)]
    # Integer bounds with a common denominator. Each sign must hold
    # despite two independent six-decimal roundings and the proof slack.
    for t in product(range(33),repeat=4):
        n=sum(t)
        if n%2:
            continue
        lo,hi=gap(t)
        a,b=adjusted((lo,hi))
        assert hi < -PAD or lo > PAD
        assert b < -PAD or a > PAD
        closest[0]=min(closest[0],max(lo,-hi))
        closest[1]=min(closest[1],max(a,-b))
        c=counts[n//2]
        c.update(tested=1,exact_g64=int(lo>0),site_g64=int(a>0),changes=int(lo>0 and b<0))
        if lo>0 and b<0:
            events.append(t)
    data=[dict(repeated_pairs=n,**v) for n,v in enumerate(counts)]
    save(out/"search.csv",data)
    totals=sum(counts,Counter())
    assert totals["tested"]==(33**4+1)//2
    events.sort(key=lambda t:(sum(t),t))
    assert len(events)==totals["changes"] and events[0]==(29,1,5,7)
    return events,dict(**totals,min_pairs=sum(events[0])//2,
                       closest_exact_micro=closest[0]*10**6//UNIT,
                       closest_joint_micro=closest[1]*10**6//UNIT)


def construct(t):
    """One deterministic lane allocation for each of the even-sum histograms."""
    assert sum(t)%2==0 and len(t)==4 and all(0<=x<=32 for x in t)
    left=[v//2 for v in t]
    for _ in range(sum(t)//2-sum(left)):
        j=next(i for i,x in enumerate(t) if 2*left[i]<x)
        left[j]+=1
    right=[a-b for a,b in zip(t,left)]
    assert sum(right)==sum(left) and max(right+left)<=16
    src=[32*(3-i)+2*k for i,n in enumerate(left) for k in range(n)]
    dst=[32*(4+i)+2*k+1 for i,n in enumerate(right) for k in range(n)]
    z=np.tile(np.arange(256,dtype=np.int32),32)
    z[dst]=z[src]
    a=64+z//2
    u=(z%2)*64+(z//2)%64
    x=np.stack([a,a+128,u,u+256],axis=1)*(1+512+512**2)
    assert x.dtype==np.int32 and x.shape==(8192,4) and 0<=x.min()<=x.max()<512**3
    return x,list(zip(src,dst,strict=True))


def manual(pairs):
    # The two competing histograms by direct counting. Each row has 12 disjoint cells.
    short=Counter({(16,2,k):1024*12 for k in (1,2)})
    long=Counter({(16,8,1<<i):256*12 for i in range(8)})
    for i,j in pairs:
        a,b=1<<(i//32),1<<(j//32)
        assert i<128<=j and not i%2 and j%2 and a!=b
        long[16,8,a]-=12
        long[16,8,b]-=12
        long[16,8,a|b]+=12
    return short,long


def cpu(x,tables):
    # Independent scalar check on the 256 possible words, then map all 8192 rows.
    answers={}
    for a,b,k,l in set(map(tuple,x.tolist())):
        def value(i,j):
            return prod(int(f[(i//512**d)%512,(j//512**d)%512]) for d,f in enumerate(tables))
        answers[a,b,k,l]=(2*value(a,k)*value(b,l)-value(a,l)*value(b,k))%Q
    z=np.array([answers[tuple(row)] for row in x.tolist()],dtype=np.int32)
    assert np.array_equal(z,score(x,tables,9)%Q)
    return z


def plans_for(x,pairs,hw,profiles):
    codes=((x[:2048,None,:]//np.array([1,512,512**2])[None,:,None])%512).tolist()
    plans=[]
    for name in NAMES:
        c,row=capture(x,9,name,profiles[9][name],hw)
        assert c==walk(codes,9,name)
        assert all(t[0]!=4 for t in c)
        assert row["geometry"]==row["arithmetic"]
        plans.append(dict(name=name,counts=c,hardware=round(row["hardware"]*1e6),
                          geometry=round(row["geometry"]*1e6)))
    i,j=NAMES.index("g64"),NAMES.index("g256")
    assert (plans[i]["counts"],plans[j]["counts"])==manual(pairs)
    assert plans[i]["hardware"]==plans[j]["hardware"]==min(p["hardware"] for p in plans)
    return plans


def unpack(data,k):
    return [d[k] for d in data]


def classify(plans,data):
    # For a bound |Z| < Q-1/2 and exact cell decoding, the unrestricted
    # numerical-only interval also applies. See the magnitude argument.
    methods=(*MODES,"joint_site","code","capped")
    row={}
    for k in methods:
        v=unpack(data,"numerical" if k=="capped" else k)
        for combined in (False,True):
            signs=compare(plans,v,combined)
            winners=best(signs)
            assert len(winners)==1,(k,winners)
            w=winners[0]
            j=NAMES.index(w)
            # Prove a strict win by direct comparison against every rival.
            from prices13 import PAIRS
            for sign,(m,n) in zip(signs,PAIRS,strict=True):
                if j in (m,n):
                    assert sign==("<" if j==m else ">"),(k,m,n,sign)
            key=k+("_mixed" if combined else "")
            row[key]=w
        assert row[k]==row[k+"_mixed"]
    assert row["exact"]==row["numerical"]==row["modular"]==row["capped"]
    assert row["joint"]==row["joint_site"]==row["code"]
    return row


def study(out):
    events,stats=points(out)
    hw,profiles,_,_=load("confirm_small",ROOT/"planning/results/confirm_small")
    with np.load(ROOT/"scores/results/model.npz",allow_pickle=False) as f:
        table=f["f9"]
    table_digest=sha(table)
    plans_csv=[]
    summary=[]
    signs=[]
    src=[]
    minimal=[]
    for k,t in enumerate(events+[(0,0,0,0),(32,32,32,32)]):
        x,pairs=construct(t)
        y=cpu(x,table)
        plans=plans_for(x,pairs,hw,profiles)
        data,info=zip(*(enclose(p) for p in plans))
        i,j=NAMES.index("g64"),NAMES.index("g256")
        assert info[i]["all_pairs"]
        assert all(v["outer_single"] and v["any_site_cap"]-v["radius_hi"]<TOL for v in info)
        results=classify(plans,data)
        changed=results["joint"]!=results["exact"]
        assert changed==(k<len(events))
        if changed:
            assert results["exact"]=="g64" and results["joint"]=="g256"
        signs.append(dict(case=k,**results))
        for p,d,attr in zip(plans,data,info,strict=True):
            fields={}
            for m in ("numerical","joint_site","joint","entropy"):
                a,b=micro(d[m])
                fields[m+"_lo"]=a
                fields[m+"_hi"]=b
            plans_csv.append(dict(case=k,plan=p["name"],hardware=p["hardware"],
                                 exact=p["geometry"],**fields,
                                 matched=rounded(d["code"]),pair_star=attr["all_pairs"]))
        def delta(mode):
            a,b=data[j][mode],data[i][mode]
            return a[0]-b[1],a[1]-b[0]
        def encloses(interval,box):
            return interval[0]<=box[0]<=box[1]<=interval[1]
        a,b=gap(t)
        assert encloses((a-100000,b+100000),delta("exact"))
        assert encloses(adjusted((a,b)),delta("joint_site"))
        before=micro(delta("exact"))
        after=micro(delta("joint_site"))
        # In the unrestricted regime g256 may be still cheaper.
        bound=micro(delta("joint"))
        if k==0:
            minimal=[dict(source=a,destination=b) for a,b in pairs]
        summary.append(dict(case=k,kind="reversal" if changed else "control",
                      repeated_pairs=len(pairs),t1=t[0],t3=t[1],t5=t[2],t7=t[3],
                      old_lo=before[0],old_hi=before[1],site_lo=after[0],site_hi=after[1],
                      joint_lo=bound[0],joint_hi=bound[1],**{m:results[m] for m in MODES},
                      capped=results["capped"],conventional=results["code"]))
        src.append(dict(case=k,input_sha=sha(x),table_sha=table_digest,output_sha=sha(y),
                        unique_queries=len(np.unique(x,axis=0)),outputs=len(y)))
    save(out/"challenge.csv",summary)
    save(out/"orders.csv",signs)
    save(out/"challenges_by_plan.csv",plans_csv)
    save(out/"queries.csv",src)
    save(out/"copies.csv",minimal)
    return dict(**stats,controls=2,checked_plans=len(plans_csv),cpu_scores=sum(r["outputs"] for r in src),
                first=summary[0],f9_sha256=table_digest)
