"""Interval certificates for one numerical error tensor over the full product."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(1, str(ROOT/"trace_study"))
from geometry import UNIT, MICRO, ceil, terminal_heights, width, evaluate, rounded, save
from saved import cases_from, read
import extra
from trace_inputs import NAMES, load, capture
from swap import construct
from all_budgets import certified, ranking
from decisions import blend_intervals, blend, PAIRS, cmp

DATA = ROOT/"trace_study"/"results"


def cases():
    saved = cases_from(DATA)
    added = extra.cached(DATA)
    hw, profiles, _, _ = load("confirm_small",ROOT/"planning/results/confirm_small")
    for k in (0,1):
        arr = construct(k)
        plans = []
        for name in NAMES:
            counts,row = capture(arr,9,name,profiles[9][name],hw)
            plans.append(dict(name=name, counts=counts, hardware=round(row["hardware"]*MICRO),
                              geometry=round(row["geometry"]*MICRO)))
        added.append((dict(panel="swap",case=k,h=9,n=8192,kind="swap",seed=0),plans))
    return saved+added


def whole_width(counts):
    n = max(t[1] for t in counts)
    assert n in (2,4,8)
    # V6 places direct sources at (0,0) and consumers at (1,y).
    # The optional prefill has endpoints (0,0) and (3/4,0).
    assert any(d in (12,16) for d,_,_ in counts)
    assert all(d == 12 or m == n for d,m,_ in counts)
    mask = 0
    for d,m,bits in counts:
        if d != 12:
            mask |= bits
    assert mask == (1<<n)-1
    ys = terminal_heights(n,mask)
    assert ys[0] < 0 < ys[-1]
    return width(16,ys)


def price(counts):
    return tuple(sum(v*evaluate(t)[0][i] for t,v in counts.items()) for i in (0,1))


def sufficient_exponent(a, diameter, gap):
    # For K <= 2^(a-p), loss < 2*diameter/(2^p-1).
    # Reserve an extra internal unit before the rounding boundary.
    assert gap > 1
    p = (2*diameter//(gap-1)+1).bit_length()
    assert 2*diameter < (gap-1)*((1<<p)-1)
    assert p > 0 and 2*diameter >= (gap-1)*((1<<(p-1))-1)
    return a-p


def reduction(a, diameter, k):
    p = a-k
    if p <= 0:
        raise ValueError("Outside logarithmic certificate domain")
    # Large denominators give an upper enclosure of a single internal unit.
    if p > (2*diameter).bit_length():
        return 1
    return ceil(2*diameter,(1<<p)-1)


def certificate(plan,ids):
    counts = plan["counts"]
    n = sum(counts.values())
    lo,hi = price(counts)
    u = rounded((lo,hi))
    assert u == plan["geometry"]
    left = ceil((2*u-1)*UNIT,2*MICRO)
    gap = lo-left
    assert gap > 1
    dmin,dmax = whole_width(counts)
    a = lo//dmax
    assert a == hi//dmin
    k = sufficient_exponent(a,dmax,gap)
    # As a second, weaker bound, remove values in one repeated group.
    t = min(counts,key=lambda t:(-counts[t],evaluate(t)[3][1],t))
    rep = counts[t]
    group_d = evaluate(t)[3][1]
    kg = sufficient_exponent(4*rep,group_d,gap)
    assert rounded((lo-reduction(a,dmax,k),hi))==u
    assert rounded((lo-reduction(4*rep,group_d,kg),hi))==u
    return dict(plan=plan["name"], labels=n, micro_price=u, global_floor=a, safe_log2_K=k,
        repeated=rep, group_id=ids[t], group_safe_log2_K=kg, support_log2=4*n,
        gap_units=gap, full_width_hi_units=dmax), (lo,hi)


def signs(v):
    return "".join({-1:"<",0:"=",1:">"}[cmp(v[i],v[j])] for i,j in PAIRS)


def candidate_signs(plans,boxes):
    h = [p["hardware"] for p in plans]
    keys = [tuple(sorted(p["counts"].items())) for p in plans]
    g = [p["geometry"] for p in plans]
    out = {}
    # Identical histograms have the same target up to permutations of local
    # registers and the same budget. Their optimal prices really are tied.
    for mode, intervals, labels, six in (
            ("price",boxes,keys,g),("mixed",blend_intervals(h,boxes),list(zip(h,keys)),blend(h,g))):
        r = certified(intervals,labels)
        assert r == ranking(six), (mode,r,ranking(six))
        out[mode] = signs(r)
        out[mode+"_winner"] = NAMES[r.index(0)]
    return out


def audit(out, jobs):
    ids = {tuple(int(r[k]) for k in ("offset_16","warps","mask")):int(r["id"])
           for r in read(DATA/"catalog.csv")}
    plans_table, pair_table, facts = [], [], []
    by_case = []
    for case,plans in jobs:
        rows = []
        for plan in plans:
            row,interval = certificate(plan,ids)
            plans_table.append(dict(panel=case["panel"],case=case["case"],**row))
            rows.append((row,interval))
        by_case.append(rows)
    budget = min(r["safe_log2_K"] for r in plans_table)
    group_budget = min(r["group_safe_log2_K"] for r in plans_table)
    assert 2**group_budget > max(r["labels"] for r in plans_table)
    for (case,plans),vec in zip(jobs,by_case,strict=True):
        boxes = []
        assert [p["name"] for p in plans] == NAMES
        for r,(lo,hi) in vec:
            loss = reduction(r["global_floor"],r["full_width_hi_units"],budget)
            bounds = lo-loss,hi
            assert rounded(bounds) == r["micro_price"]
            boxes.append(bounds)
        signs_row = candidate_signs(plans,boxes)
        pair_table.append(dict(**case,**signs_row))
    save(out/"pairs.csv",pair_table)
    save(out/"pair_key.csv",[dict(position=i+1,left=NAMES[a],right=NAMES[b]) for i,(a,b) in enumerate(PAIRS)])
    for name,pred in (("archived",lambda x:x not in ("new","swap")),
                      ("new",lambda x:x=="new"),("swap",lambda x:x=="swap")):
        rows = [r for r in plans_table if pred(r["panel"])]
        orders = [r for r in pair_table if pred(r["panel"])]
        save(out/(name+".csv"),rows)
        limit = min(rows,key=lambda r:r["safe_log2_K"])
        facts.append(dict(panel=name, workloads=len(orders), candidates=len(rows), pairs_per_mode=len(orders)*45,
            min_labels=min(r["labels"] for r in rows),max_labels=max(r["labels"] for r in rows),
            min_repetitions=min(r["repeated"] for r in rows), min_exponent=min(r["global_floor"] for r in rows),
            group_log2_K=min(r["group_safe_log2_K"] for r in rows),
            safe_log2_K=limit["safe_log2_K"], limit_panel=limit["panel"], limit_case=limit["case"],
            limit_plan=limit["plan"],pure_ties=sum(r["price"].count("=") for r in orders),
            mixed_ties=sum(r["mixed"].count("=") for r in orders), changed_pairs=0))
    save(out/"panels.csv",facts)
    # Larger thresholds are diagnostics of this sufficient test alone.
    thresholds = sorted({0,18,group_budget,group_budget+1,budget,budget+1,
                         min(r["global_floor"] for r in plans_table),
                         *(r["safe_log2_K"] for r in facts)})
    sensitivity = []
    for k in thresholds:
        sensitivity.append(dict(log2_K=k, candidates=len(plans_table),
            by_group=sum(k<=r["group_safe_log2_K"] for r in plans_table),
            by_sum=sum(k<=r["safe_log2_K"] for r in plans_table),
            outside_sum_domain=sum(k>=r["global_floor"] for r in plans_table)))
    save(out/"thresholds.csv",sensitivity)
    return dict(plans=len(plans_table), workloads=len(pair_table), pairs_per_mode=len(pair_table)*45,
        group_log2_K=group_budget,safe_log2_K=budget, panels=facts,
        min_support_exponent=min(r["support_log2"] for r in plans_table),
        unit_power=UNIT.bit_length()-1, min_rounding_gap_units=min(r["gap_units"] for r in plans_table))
