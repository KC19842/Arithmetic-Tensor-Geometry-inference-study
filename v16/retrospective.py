"""Descriptive use of the held-out blocks, separate from the decision proofs."""
from decimal import Decimal as D, localcontext
import json
from math import prod
from evidence import require,write,index
from compare import raw_group,primary,medians,fitted
from geometry16 import NAMES,IDS,S,PAD,ceil_div
from fractions import Fraction as F


def fmt(x,d=14):
    return format(x,f".{d}f")


def price_sensitivity(fresh,stages,out):
    small,large=fresh["354"][1:3]
    require((small.name,large.name)==("g64","g256"))
    z=large.lower-small.upper-2*PAD
    w=large.width
    rows=[]
    with localcontext() as ctx:
        ctx.prec=70
        for name,f in stages.items():
            charge=f(large)
            loss=ceil_div(charge.numerator,charge.denominator)
            used=max(large.v15,large.lower-loss)
            gap=used-small.upper-2*PAD
            require(min(t.v15 for t in fresh["354"] if t.name not in ("g64","g256"))>small.upper+2*PAD)
            rows.append(dict(stage=name,loss_up_units=loss,used_lo_units=used,gap_units=gap,
                margin=fmt(D(gap)/S,22),strict=int(gap>0)))
        result=dict(width_up_units=w,nominal_lo_units=large.lower,feasible_hi_units=small.upper,
            g256_bits=large.bits,g256_repeated=large.overlap_bits,g64_bits=small.bits,
            threshold_before_ceiling=str(F(z,w)),threshold_decimal=fmt(D(z)/w,30),
            threshold_strict_with_ceiling=str(F(z-1,w)),margins=rows)
    write(out/"margins.csv",rows)
    return result


def timing(src,fresh,out):
    model=json.loads(src.read("v15/raw/confirm/model.json"))
    old=index((r for r in src.result("engineering/cases") if r["phase"]=="confirm"),"cid")
    choices=[]
    special=[]
    for g in sorted(fresh,key=int):
        for item in sorted(raw_group(src,g),key=lambda x:x["case"]["cid"]):
            c=item["case"]
            ref=old[str(c["cid"])]
            times=[D(str(x)) for x in medians(item["blocks"],"eval")]
            require(times==[D(ref[p]) for p in NAMES])
            f=fitted(c,0,model)
            j=min(IDS,key=f.__getitem__)
            optimal=min(IDS,key=times.__getitem__)
            decision=index(item["decisions"],"probes","method")
            require(decision[0,model["best"]["0"]]["chosen"]==NAMES[j])
            choices.append(dict(cid=c["cid"],group=g,seed=c["seed"],primary=primary(c),fitted=NAMES[j],
                                fitted_us=times[j],best=NAMES[optimal],best_us=times[optimal]))
            if g=="354":
                require((c["seed"],c["h"],c["kind"])==(61028,8,"pairs"))
                require(all(decision[0,m]["chosen"]=="g64" for m in ("price","combined")))
                special.append(dict(cid=c["cid"],arm=c["arm"],n=c["n"],g64_us=times[1],
                      g256_us=times[2],faster256=int(times[1]>times[2])))
    require(len(choices)==len(old)==2400 and len(special)==10)
    write(out/"held_out.csv",choices)
    write(out/"group354.csv",special)
    with localcontext() as ctx:
        ctx.prec=65
        def ratio(data,n):
            return (sum(x.ln() for x in data)/n).exp()
        a=[r["g64_us"]/r["g256_us"] for r in special]
        summary=dict(wins=sum(x>1 for x in a),cases=10,switch_all=fmt(ratio(a,len(choices))),
                     hindsight=fmt(ratio([max(D(1),x) for x in a],len(choices))))
        for cohort in ("all","primary"):
            cases=[r for r in choices if cohort=="all" or r["primary"]]
            n=len(cases)
            require(n==(2400 if cohort=="all" else 320))
            oracle=ratio([r["fitted_us"]/r["best_us"] for r in cases],n)
            # Check the threshold without any logarithm or rounded division.
            exact=prod(F(r["fitted_us"])/F(r["best_us"]) for r in cases)
            require(exact<F(103,100)**n)
            summary[cohort]=dict(cases=n,groups=len(set(r["group"] for r in cases)),
                                  seeds=len(set(r["seed"] for r in cases)),
                                  within_menu_ratio=fmt(oracle),below_103=True)
    return summary
