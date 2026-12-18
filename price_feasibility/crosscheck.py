"""Stand-alone V13 verifier. No numerical packages or project imports."""
import csv
from collections import Counter, defaultdict
from decimal import Decimal as D, localcontext
from functools import lru_cache
from itertools import combinations
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"trace_study"/"results"
MICRO=10**6
TOL=D("0.0000001")
MENU="packed g64 g256 two_near two_far memo_near memo_far tile8 tile32 tile64".split()


def read(p):
    with p.open("r",encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def length(y):
    return (1+D(y)**2).sqrt()


def verify_search(dest):
    # Independently evaluate twice the half-perimeter change under a merge.
    # Use scaled integers, looping over total duplicate count first.
    scale=10**30
    radii=[length(D(k)/16) for k in (1,3,5,7)]
    r=length(D(1)/4)
    u=round((sum(radii)/4-r)*2048*48*scale)
    savings=[round((radius-D(2*j+1)/16)*24*scale) for j,radius in enumerate(radii)]
    threshold=round((radii[3]-r)*scale)
    events={}
    p=read(dest/"search.csv")
    count=0
    for n in range(65):
        tests=before=after=0
        for a in range(max(0,2*n-96),min(2*n,32)+1):
            for b in range(max(0,2*n-a-64),min(2*n-a,32)+1):
                end=2*n-a-b
                for c in range(max(0,end-32),min(end,32)+1):
                    d=end-c
                    v=u-a*savings[0]-b*savings[1]-c*savings[2]-d*savings[3]
                    # The accumulated error is below 130 units of 10^-30.
                    assert abs(v)>scale//500 and abs(v-threshold)>scale//200
                    tests+=1
                    before+=v>0
                    after+=v>threshold
                    if 0<v<threshold:
                        events[a,b,c,d]=v
        assert list(map(int,p[n].values()))==[n,tests,before,after,before-after]
        count+=tests
    records=read(dest/"challenge.csv")
    matched=set()
    candidates=defaultdict(dict)
    for row in read(dest/"challenges_by_plan.csv"):
        candidates[row["case"]][row["plan"]]=row
    for row in records:
        t=tuple(int(row[k]) for k in ("t1","t3","t5","t7"))
        case=candidates[row["case"]]
        arr=[case[name] for name in MENU]
        assert len(case)==10
        if row["kind"]=="reversal":
            matched.add(t)
            old=D(events[t])*MICRO/scale
            new=D(events[t]-threshold)*MICRO/scale
            assert int(row["old_lo"])<=old<=int(row["old_hi"])
            assert int(row["site_lo"])<=new<=int(row["site_hi"])
            assert new<0<old
        # Direct strict comparison of each winner against all nine others,
        # without using a ranking helper or assuming intermediate ranks.
        for kind in ("exact","numerical","joint","joint_site","matched"):
            name=row[{"matched":"conventional","joint_site":"joint"}.get(kind,kind)]
            win=case[name]
            top=kind if kind in ("exact","matched") else kind+"_hi"
            low=kind if kind in ("exact","matched") else kind+"_lo"
            for i in arr:
                if win!=i:
                    assert int(win["hardware"])<=int(i["hardware"])
                    assert int(win[top])+1<int(i[low])
        assert row["exact"]==row["numerical"]==row["modular"]==row["capped"]
        assert row["joint"]==row["conventional"]
    assert matched==set(events) and len(records)==len(events)+2
    return dict(histograms=count,switches=len(matched),ten_way=len(records))


@lru_cache(None)
def geometry(d,n,mask):
    if d==12:
        return D("0.75"),D("0.75")
    y=[(D(i)+D(".5"))/n-D(".5") for i in range(n) if mask>>i&1]
    dx=D(d)/16
    points=[(D(0),D(0))]+[(dx,v) for v in y]
    # Traverse the boundary explicitly. Intermediate collinear sites
    # contribute adjacent distances along the vertical segment.
    w=sum(((x-a)**2+(z-b)**2).sqrt()
        for (x,z),(a,b) in zip(points,points[1:]+points[:1]))/2
    return w,w-max(y)+min(y)


def med(v):
    return sum(sorted(v)[4:6])/2


def panels(dest):
    catalog={r["id"]:tuple(int(r[f]) for f in ("offset_16","warps","mask"))
             for r in read(DATA/"catalog.csv")}
    groups=defaultdict(dict)
    sources=[("archived","histograms.csv"),("swap","swap.csv")]
    sources.extend(("new","new_h"+str(h)+".csv") for h in (7,8,9))
    for panel,name in sources:
        for r in read(DATA/name):
            k=(r.get("panel",panel),r.get("case",r.get("swap")))
            c={catalog[a]:int(b) for a,b in (x.split("x") for x in r["type_counts"].split())}
            h=D(r["hardware"])/(MICRO if panel=="swap" else 1)
            groups[k][r["plan"]]=c,h
    ours={(r["panel"],r["case"],r["plan"]):r for r in read(dest/"candidates.csv")}
    indices={(r["panel"],r["case"],r["mode"]):r for r in read(dest/"pairs.csv")}
    signs_total=0
    for k,plans in groups.items():
        h=[]
        w=[]
        capped=[]
        lower=[]
        keys=[]
        for name in MENU:
            c,u=plans[name]
            p=ours[k+(name,)]
            value=4*sum(n*geometry(*t)[0] for t,n in c.items())
            best=max(geometry(*t)[1] for t in c if t[0]!=4)
            m=max(t[1] for t in c)
            radius=length(D(m-1)/(2*m))
            assert best<=radius+D("1e-50")
            assert round(value*MICRO)==int(p["exact"])
            assert round((value-best)*MICRO)==int(p["conventional"])
            # Use a looser 10^-7 price allowance and 10^-6 on each side
            # for an independent ordering check, including decimal rounding.
            h.append(u)
            w.append(value)
            lower.append(value-radius-TOL-D(1)/MICRO)
            capped.append(value-best+D(1)/MICRO)
            keys.append(c)
            assert lower[-1]*MICRO<int(p["site_lo"])
            assert int(p["site_hi"])<capped[-1]*MICRO
        for mode in ("mixed","price"):
            signs=[]
            for i,j in combinations(range(10),2):
                ratio=(h[i]-h[j])/med(h) if mode=="mixed" else D(0)
                before=w[i]-w[j]+ratio*med(w)
                if before==0:
                    assert keys[i]==keys[j] and ratio==0
                    signs.append("=")
                else:
                    left=lower[i]-capped[j]+min(ratio*med(lower),ratio*med(capped))
                    right=capped[i]-lower[j]+max(ratio*med(lower),ratio*med(capped))
                    assert (before<0 and right<0) or (before>0 and left>0)
                    signs.append("<" if before<0 else ">")
            actual=indices[k+(mode,)]
            assert "".join(signs)==actual["joint_site"]==actual["exact"]
            signs_total+=len(signs)
    return dict(cases=len(groups),pair_checks=signs_total)


def verify(dest):
    with localcontext() as ctx:
        ctx.prec=70
        return dict(**verify_search(dest),**panels(dest))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    print(verify(Path(__file__).resolve().parent/"results"))
