"""Whole-word filter theorem applied to fixed V14 boxes. Also a separate 36-case audit."""
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from math import prod
from random import Random
import sys
from support import HERE, BASE, compare_or_write, rows, save, record, require, unique

sys.path.insert(0,str(BASE/"unrestricted"))
import panel
from panel import UNIT, MICRO, PAIRS, PAD, NAMES
from prices13 import compare, best

Q=1<<26
KEEP=(1-Fraction(1,Q*Q-1))*(1-Fraction(2,Q))/3
require(KEEP**200*2**317>1)
OLD=BASE/"unrestricted"/"results"
TRACE=BASE/"trace_study"/"results"


def certified(plan):
    counts=plan["counts"]
    allsites=[set(panel.points(t)) for t in counts]
    common=set.intersection(*allsites)
    old,upper,_,_=panel.certificates(plan)
    start=old["centers"]
    w=panel.certify.price(counts)
    radius=panel.certify.whole_width(counts)[1]
    bound=w[0]-(317*radius+199)//200 if common else 0
    end=max(start,bound)
    require(start<=end<=upper)
    return (start,upper),(end,upper),dict(common=int(bool(common)),applied=int(bound>start),
        nominal_lo=w[0],nominal_hi=w[1],width_hi=radius,v14_lo=start,
        filter_lo=bound if common else "",v15_lo=end,feasible_hi=upper)


def decimal_panel(winners):
    """Independent decimal check from original histograms, no imported geometry functions."""
    cat=unique(rows(TRACE/"catalog.csv"),lambda r:int(r["id"]))
    source=rows(TRACE/"histograms.csv")+[dict(r,panel="new") for r in rows(TRACE/"new_h8.csv")]
    index=unique(source,lambda r:(r["panel"],int(r["case"]),r["plan"]))
    D=Decimal
    with localcontext() as ctx:
        ctx.prec=75
        for row in winners:
            values=[]
            for name in (row["winner"],row["other"]):
                r=index[row["panel"],row["case"],name]
                w=D(0)
                extreme=set()
                h=[]
                for v in r["type_counts"].split():
                    t,k=map(int,v.split("x"))
                    d,n,m=map(int,(cat[t]["offset_16"],cat[t]["warps"],cat[t]["mask"]))
                    require(d==16 and n=={"g64":2,"g256":8}[name])
                    y=[(D(i)+D(".5"))/n-D(".5") for i in range(n) if m>>i&1]
                    dist=[(1+y0*y0).sqrt() for y0 in y]
                    w+=2*k*(min(y)*-1+max(y)+dist[0]+dist[-1])
                    if len(y)==1:
                        extreme.add(abs(y[0]))
                    h.extend(y)
                a=max(h)
                require(a==-min(h) and a in extreme)
                diameter=(1+a*a).sqrt()
                values.append((w,w-diameter,w-D(317)/200*(diameter+a),D(r["hardware"])))
                require(w.quantize(D(".000001"))==D(r["base"] if "base" in r else r["geometry"]))
            win,lose=values
            margin=lose[2]-win[1]-D(".000001")
            require(win[3]==lose[3] and margin>0)
            diff=margin-D(row["margin_units"])/UNIT
            require(0<=diff<D("1e-19"),diff,row)
            row["independent_margin"]=f"{margin:.12f}"
            row["nominal_gap"]=f"{lose[0]-win[0]:.12f}"


def verify_mask(out):
    """Enumerate all odd-sign hashes in a small modulus, with wrong-sector words."""
    q=8
    words=list(product(range(2),repeat=3))
    odds=range(1,q,2)
    examples=[]
    for good,bad in product(words,repeat=2):
        if good==bad:
            continue
        collision=total=0
        for weights in product(odds,repeat=3):
            def h(word):
                return prod(t if v else 1 for v,t in zip(word,weights))
            total+=1
            d=h(good)-h(bad)
            if d%q==0:
                collision+=1
            else:
                for diag in range(1-q,q):
                    x=(q+diag)*d
                    require(q*q%(2*(abs(x)&-abs(x)))==0)
        require(collision*q==2*total)
        examples.append(dict(good="".join(map(str,good)),bad="".join(map(str,bad)),
                             trials=total,collisions=collision))
    save(out/"hashes.csv",examples)
    # Full grid, with a random integer residual on the diagonal and one off target.
    # Add dense signed lifts at every cell. Evaluate the two local products literally.
    rng=Random(150315)
    data=[]
    for trial in range(128):
        code=[[rng.randrange(1,Q,2) for _ in range(2)] for _ in range(3)]
        values=[prod(c[x] for c,x in zip(code,v)) for v in words]
        # Four rows, each reads (i,j), remote readers see (i,i,j).
        for r in range(4):
            target=words.index((r//2,r//2,r%2))
            bad=rng.choice([i for i in range(8) if i!=target])
            if (values[target]-values[bad])%Q==0:
                continue
            diagonal=rng.randrange(1-Q,Q)
            off=rng.choice([-2,-1,1,2])
            x=(Q+diagonal)*(values[target]-values[bad])
            low=abs(x)&-abs(x)
            require(low<Q*Q)
            for i in range(8):
                lift=rng.getrandbits(256)*rng.choice([-1,1])
                base=Q*int(i==target)+diagonal*int(i==target)+off*int(i==bad)+Q*Q*lift
                masked=base*values[i]-base*values[bad]
                require(masked%low==0 and (masked//low)%2==int(i==target))
            data.append(dict(trial=trial,row=r,good=target,bad=bad,diagonal=diagonal,off=off,
                             divisor=low,hash_good=values[target],hash_bad=values[bad]))
    save(out/"filters.csv",data)
    return dict(hash_pairs=len(examples),hash_trials=sum(r["trials"] for r in examples),
                full_Q_rows=len(data),full_Q_cells=len(data)*8)


def run(out):
    require(__debug__,"V14 dependencies require Python assertions")
    old=unique(rows(OLD/"signs.csv"),lambda r:(r["panel"],int(r["case"]),r["mode"]))
    prior=unique(rows(OLD/"plans.csv"),lambda r:(r["panel"],int(r["case"]),r["plan"]))
    plans_table=[]
    decisions=[]
    winners=[]
    stats={"price":Counter(),"mixed":Counter()}
    jobs=panel.certify.cases()
    for desc,plans in jobs:
        p,c=desc["panel"],desc["case"]
        before,after=[],[]
        require([v["name"] for v in plans]==list(NAMES))
        for v in plans:
            a,b,data=certified(v)
            prev=prior[p,c,v["name"]]
            require(int(prev["centers"])==a[0]*MICRO//UNIT and int(prev["upper"])==-((-a[1]*MICRO)//UNIT))
            before.append(a)
            after.append(b)
            plans_table.append(dict(panel=p,case=c,plan=v["name"],**data))
        for mode in stats:
            prior_row=old[p,c,mode]
            raw=prior_row["exact"]
            start=compare(plans,before,mode=="mixed")
            final=compare(plans,after,mode=="mixed")
            require(start==prior_row["centers"] and len(final)==45)
            require(all(x=="?" or x==y for x,y in zip(start,final)))
            resolved=sum(x=="?" and y!="?" for x,y in zip(start,final))
            reverse=sum(y!="?" and y!=r for y,r in zip(final,raw))
            winner=best(final)
            new=len(winner)==1 and len(best(start))>1
            stats[mode].update(cases=1,pairs=45,v14_open=start.count("?"),resolved=resolved,
                 v15_open=final.count("?"),reversed=reverse,v14_winners=int(len(best(start))==1),
                 v15_winners=int(len(winner)==1),changed_winners=int(len(winner)==1 and best(raw)!=winner))
            decisions.append(dict(panel=p,case=c,mode=mode,exact=raw,v14=start,v15=final,
                         prior=" ".join(best(start)),winner=" ".join(winner),resolved=resolved))
            if not new:
                continue
            require(set(best(start))=={"g64","g256"} and winner==best(raw))
            if mode=="mixed":
                require(winners[-1]["winner"]==winner[0] and (winners[-1]["panel"],winners[-1]["case"])==(p,c))
                continue
            i,j=sorted((NAMES.index("g64"),NAMES.index("g256")),key=lambda x:NAMES[x]!=winner[0])
            require(plans[i]["hardware"]==plans[j]["hardware"])
            # For this specific decision the mixed score cancels exactly.
            m=after[j][0]-after[i][1]-2*PAD
            require(m>0)
            winners.append(dict(panel=p,case=c,pattern=desc["kind"],winner=NAMES[i],other=NAMES[j],
                                winner_upper=after[i][1],other_lower=after[j][0],margin_units=m,
                                padded_margin_floor_micro=m*MICRO//UNIT))
    require(len(jobs)==556 and len(winners)==36 and all(v["v15_winners"]==556 for v in stats.values()),stats)
    decimal_panel(winners)
    winners.sort(key=lambda r:r["margin_units"])
    checks=verify_mask(out)
    save(out/"plans.csv",plans_table)
    save(out/"decisions.csv",decisions)
    save(out/"winners.csv",winners)
    save(out/"coverage.csv",[dict(mode=k,**v) for k,v in stats.items()])
    result=dict(stats=stats,unit=UNIT,pad=PAD,coefficient="317/200",checks=checks,
                common=sum(x["common"] for x in plans_table),improved=sum(x["applied"] for x in plans_table),
                closest=winners[0],counts=Counter(x["winner"] for x in winners))
    record(out/"summary.json",result)
    print(result,flush=True)


if __name__=="__main__":
    compare_or_write(run,HERE/"results"/"traces")
