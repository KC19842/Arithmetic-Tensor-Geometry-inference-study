"""Evaluate the new feasibility tests on every unchanged V9 trace."""
from collections import Counter
from prices13 import (NAMES, PAIRS, blend, certify, compare, enclose, known, best,
                       save, rounded, micro)


def count(order,ref):
    assert len(order)==len(ref)==len(PAIRS)
    diff=sum(x!="?" and x!=y for x,y in zip(order,ref))
    k=len(best(order))
    return dict(inputs=1,pairs=len(ref),ties=order.count("="),unresolved=order.count("?"),
                contradictions=diff,unique_stable_winner=int(k==1),open_winner=int(k>1))


def audit(out):
    cases=certify.cases()
    intervals=[]
    pairs=[]
    total={}
    measures=Counter()
    for desc,plans in cases:
        assert [p["name"] for p in plans]==NAMES
        boxes,info=zip(*(enclose(p) for p in plans))
        for p,d,v in zip(plans,boxes,info,strict=True):
            measures.update({k:v[k] for k in ("all_pairs","outer_single")})
            i,j=micro(d["joint_site"])
            a,b=micro(d["joint"])
            intervals.append(dict(panel=desc["panel"],case=desc["case"],plan=p["name"],
                exact=p["geometry"],site_lo=i,site_hi=j,joint_lo=a,joint_hi=b,
                conventional=rounded(d["code"]),pair_star=v["all_pairs"],outer_edge=v["outer_single"]))
        tag=desc["panel"] if desc["panel"] in ("new","swap") else "archived"
        for mixed in (False,True):
            mode="mixed" if mixed else "price"
            h=[p["hardware"] for p in plans]
            g=[p["geometry"] for p in plans]
            ref=known(blend(h,g) if mixed else g)
            data=dict(panel=desc["panel"],case=desc["case"],mode=mode)
            for kind in boxes[0]:
                order=compare(plans,[r[kind] for r in boxes],mixed)
                # A resolved comparison is checked against the legacy baseline.
                stats=count(order,ref)
                assert not stats["contradictions"]
                for group in (tag,"all"):
                    total.setdefault((group,mode,kind),Counter()).update(stats)
                if kind in ("exact","modular","numerical","numerical_site","joint_site","code"):
                    assert order==ref,(desc,kind,mode)
                if kind in ("exact","joint_site","joint","rank_only"):
                    data[kind]=order
            data["original_winner"]=best(ref)[0]
            data["possible_joint_winners"]=" ".join(best(data["joint"]))
            pairs.append(data)
    save(out/"candidates.csv",intervals)
    save(out/"pairs.csv",pairs)
    save(out/"pair_key.csv",[dict(column=k+1,first=NAMES[i],second=NAMES[j])
                             for k,(i,j) in enumerate(PAIRS)])
    rows=[dict(panel=k[0],mode=k[1],method=k[2],**v) for k,v in total.items()]
    save(out/"coverage.csv",rows)
    return dict(workloads=len(cases),plans=len(intervals),**measures,
        per_ranking=len(cases)*45,coverage=[r for r in rows if r["panel"]=="all"
                          and r["method"] in ("joint_site","joint","rank_only","numerical")])
