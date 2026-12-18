"""Independent calculation from the V9 trace tables using Decimal and integers."""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT/"global_error"))
from independent import read,sources,SOURCE


def equal_orders(x,y):
    # Compares all signs, including ties, without using the primary ranking code.
    for i,r in enumerate(x):
        for j in range(i):
            assert (r<x[j])==(y[i]<y[j]) and (r==x[j])==(y[i]==y[j])


def combined(v,h):
    t=sorted(v)
    k=sorted(h)
    return [a*(t[4]+t[5])+b*(k[4]+k[5]) for a,b in zip(h,v)]


def replay(out):
    with localcontext() as ctx:
        ctx.prec=65
        return run(out)


def run(out):
    # log2(1+1/sqrt(99)) < 1/7, another proof of the cutoff at epsilon=0.1.
    assert 99**2 < 99*10**2 and 109**7 < 2*99**7
    assert 99*(26*7-1)*16**11 > 100*7*52*15**11
    assert 2*15**10>16**10 and 2*15**11<16**11
    catalog=read(SOURCE/"catalog.csv")
    keys={int(r["id"]):tuple(int(r[k]) for k in ("offset_16","warps","mask")) for r in catalog}
    params={}
    for r in catalog:
        t=keys[int(r["id"])]
        w=(D(r["W_lo"])+D(r["W_hi"]))/2
        m=(D(r["m_lo"])+D(r["m_hi"]))/2
        j=(D(r["joint_lo"])+D(r["joint_hi"]))/2
        assert abs(w*(14+D(2)**(m/w)).ln()/D(2).ln()-j)<D("5e-18")
        params[t]=w,m,j
    archive=sources()
    controls={}
    for name in ("control_archived","control_new","swap"):
        for row in read(SOURCE/(name+".csv")):
            k=(row.get("panel","swap"),int(row.get("case",row.get("swap"))),row["plan"])
            controls[k]=int(row["hardware"]),int(row["base"])
    jobs=defaultdict(list)
    same=0
    for row in read(out/"traces.csv"):
        k=row["panel"],int(row["case"]),row["plan"]
        raw=archive.pop(k)
        t=keys[int(row["top"])]
        w,m,j=params[t]
        assert t[0] in (12,16) and raw[t]>=10
        assert sum(n for v,n in raw.items() if v[0] in (16,12))==int(row["crossing"])>=3024
        assert all(4*params[v][0]-params[v][2] <= 4*w-j+D("1e-15") for v in raw)
        h,g=controls.pop(k)
        original=sum(4*n*params[v][0] for v,n in raw.items())
        cost=[original]
        for a in range(1,11):
            loss=16**a-15**a
            local=original-a*(4*w-j)
            n=16**a-2*loss
            # Type count for one large alphabet split into singletons and pairs.
            block=original-4*a*w+w*(n+loss*D(2)**(m/w)).ln()/D(2).ln()
            cost.extend([local,block])
            if a==10:
                assert round(local*10**6)==int(row["local_10"])
                assert round(block*10**6)==int(row["grouped_10"])
                assert bool(int(row["same_price_at_10"]))==(abs(local-block)<D("1e-12"))
                same+=int(row["same_price_at_10"])
        cost.append(original-max(params[v][0]-params[v][1] for v in raw))
        assert round(cost[-1]*10**6)==int(row["saturated"])
        assert round(original*10**6)==g==int(row["base"])
        jobs[k[:2]].append((h,tuple(round(v*10**6) for v in cost)))
    assert not archive and not controls
    for plans in jobs.values():
        assert len(plans)==10
        hw,cols=zip(*plans)
        ref,*others=zip(*cols)
        for x in others:
            equal_orders(ref,x)
            equal_orders(combined(ref,hw),combined(x,hw))
    return dict(cases=len(jobs),same_price_at_10=same,pair_signs=len(jobs)*45*21*2)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    print(replay(Path(__file__).resolve().parent/"results"))
