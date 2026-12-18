"""Post hoc budget-matched controls, using the same correction count and hardware."""
from collections import Counter, defaultdict
from functools import lru_cache, partial
from geometry import evaluate, LOG15, terminal_heights, save
from controls import WEIGHT, quadratic, spread_value
from decisions import Curve, update, order
from all_budgets import signatures, compress
from saved import read


@lru_cache(None)
def proxy(label,t):
    base, _, chord = evaluate(t)[:3]
    if label == "chord":
        return base, chord, chord
    y = terminal_heights(t[1],t[2])
    v = quadratic(t) if label == "quadratic" else spread_value(base,y[-1]-y[0],WEIGHT)
    assert label in ("quadratic","spread")
    alt = (v[0]*LOG15[0]).__floor__(), (v[1]*LOG15[1]).__ceil__()
    return base, alt, chord


def join(runs, alternatives, end):
    i = j = start = 0
    while start <= end:
        l, r, old = runs[i]
        a, b, new = alternatives[j]
        assert max(l,a) == start
        limit = min(r,b)
        yield start, limit, old, new
        i += r == limit
        j += b == limit
        start = limit+1
    assert i == len(runs) and j == len(alternatives)


def compare(out, jobs, end):
    reference = defaultdict(list)
    for r in read(out/"all_orders.csv"):
        ranks = tuple(int(v)-1 for v in r["competition_ranks"].split())
        reference[r["panel"],int(r["case"]),r["method"]].append((int(r["start"]),int(r["stop"]),ranks))
    rows, summaries, validation = [], [], {}
    for label in ("chord","spread","quadratic"):
        checks = Counter(tested_endpoints=0, affine_certificates=0, direct_points=0, rounding_differences=0)
        metrics = defaultdict(Counter)
        for key,names,h,curves in jobs:
            alts = [Curve(c.counts,partial(proxy,label)) for c in curves]
            spans = list(signatures(h,alts,end,checks))
            for idx,mode in enumerate(("pure","mixed")):
                runs = reference[key["panel"],key["case"],mode]
                alt = compress(spans,idx,mode)
                cnt = metrics[mode]
                flag = Counter()
                assert runs[0][2] == alt[0][2]
                for a,b,x,y in join(runs,alt,end):
                    c = Counter()
                    update(c,x,y)
                    c["order_changes"] = int(x != y)
                    for field in c:
                        cnt[field] += (b-a+1)*c[field]
                        if c[field]:
                            flag[field+"_ever"] = 1
                    if x != y:
                        rows.append(dict(control=label,method=mode,**key,start=a,stop=b,
                            reversals=c["reversals"],changed_ties=c["changed_ties"],
                            first=c["top1_changes"],shortlist=c["top3_changes"],
                            joint_best=names[order(x)[0]],control_best=names[order(y)[0]],
                            joint_ranks=" ".join(str(i+1) for i in x),
                            control_ranks=" ".join(str(i+1) for i in y)))
                cnt.update(flag)
        validation[label] = dict(checks)
        for mode,cnt in metrics.items():
            assert cnt["cases"] == (end+1)*len(jobs)
            summaries.append(dict(control=label,method=mode,case_budgets=cnt["cases"],
                pair_budgets=cnt["pairs"], reversals=cnt["reversals"],changed_ties=cnt["changed_ties"],
                **{k:cnt[k] for p in ("order_changes","top1_changes","top3_changes") for k in (p,p+"_ever")}))
    save(out/"matched_ranges.csv",rows)
    save(out/"matched.csv",summaries)
    return dict(intervals=len(rows), validations=validation, totals=summaries)
