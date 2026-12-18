"""Full-budget comparisons with frozen interpolation and spread controls."""
from collections import Counter
from functools import lru_cache
from geometry import save, UNIT, terminal_heights, rounded, ceil
from geometry import evaluate as label_values
from decisions import Curve, blend, blend_intervals, update, order, cmp, PAIRS
from all_budgets import certified, ranking

WEIGHT = 20  # thousandths, set using archived traces before the new panel


def height(c):
    total = 0
    for (_, n, mask), count in c.counts.items():
        y = terminal_heights(n, mask)
        total += (y[-1]-y[0])*count
    return total


def spread(c, span, k=WEIGHT):
    return spread_value(c.base, span, k)


def spread_value(base, span, k):
    # W + (k/1000) H. The base is 4W and span is in sixteenths.
    s = k*span*UNIT
    return (4000*base[0]+s)//16000, ceil(4000*base[1]+s, 16000)


@lru_cache(None)
def quadratic(t):
    # Fitted after the swap experiment. Uses only extremal heights and width.
    lo, hi = label_values(t)[3]
    y = terminal_heights(t[1],t[2])
    v = (y[-1]-y[0])*(UNIT//16)
    return (lo+(15*v*hi+11*v*v)//(1000*hi),
            hi+ceil(15*v*lo+11*v*v, 1000*lo))


def second_moment(c):
    return tuple(sum(n*quadratic(t)[i] for t,n in c.counts.items()) for i in (0,1))


def evaluate(out, panels):
    candidates, differences, summary, sweep, check = [], [], [], [], Counter()
    for panel, cases in panels.items():
        tot, sens = {}, {}
        for case, plans in cases:
            key = dict(panel=case["panel"], case=case["case"])
            h = [p["hardware"] for p in plans]
            names = [p["name"] for p in plans]
            curves = [Curve(p["counts"]) for p in plans]
            groups = [tuple(sorted(c.counts.items())) for c in curves]
            spans = [height(c) for c in curves]
            model = {k:[getattr(c,f) for c in curves]
                     for k,f in (("base","base"), ("joint","final"), ("chord","chord"))}
            model["spread"] = [spread(c, s) for c,s in zip(curves, spans)]
            model["quadratic"] = [second_moment(c) for c in curves]
            pure = {k:[rounded(t) for t in v] for k,v in model.items()}
            assert pure["base"] == [p["geometry"] for p in plans]
            mixed = {k:blend(h, v) for k,v in pure.items()}
            ranks = {}
            for mode, cols in (("pure",pure), ("mixed",mixed)):
                for label, col in cols.items():
                    rr = ranking(col)
                    if mode == "pure":
                        raw = certified(model[label], groups)
                    else:
                        raw = certified(blend_intervals(h,model[label]), list(zip(h,groups)))
                    if raw != rr:
                        raise ArithmeticError((mode, label, key, raw, rr))
                    check[mode] += len(PAIRS)
                    ranks[mode+"_"+label] = rr
                for label in ("base","chord","spread","quadratic"):
                    left, right = cols["joint"], cols[label]
                    update(tot.setdefault((mode, label), Counter()), left, right)
                    for i,j in PAIRS:
                        a, b = cmp(left[i],left[j]), cmp(right[i],right[j])
                        if a != b:
                            differences.append(dict(**case, method=mode, control=label, left=names[i],
                                right=names[j], joint_sign=a, control_sign=b, joint_first=names[order(left)[0]],
                                control_first=names[order(right)[0]]))
            for i,c in enumerate(curves):
                candidates.append(dict(**key, plan=names[i], labels=c.n, hardware=h[i], H16=spans[i],
                    **{k:col[i] for k,col in pure.items()}, **{k:v[i]+1 for k,v in ranks.items()}))
            for k in range(31):
                values = [rounded(spread(c,s,k)) for c,s in zip(curves, spans)]
                for mode, cols, v in (("pure",pure,values), ("mixed",mixed,blend(h,values))):
                    update(sens.setdefault((mode,k),Counter()), cols["joint"], v)
        for (mode,label), counter in tot.items():
            summary.append(dict(panel=panel, method=mode, control=label, **counter))
        for (mode,k), counter in sens.items():
            sweep.append(dict(panel=panel, method=mode, thousandths=k, **counter))
            if k == WEIGHT:
                assert counter == tot[mode,"spread"]
    save(out/"controls.csv", summary)
    save(out/"disagreements.csv", differences)
    save(out/"sensitivity.csv", sweep)
    for tag in panels:
        save(out/("control_"+tag+".csv"), [r for r in candidates if (r["panel"]=="new") == (tag=="new")])
    return dict(unrounded_pair_checks=dict(check), disagreements=len(differences), comparisons=summary)
