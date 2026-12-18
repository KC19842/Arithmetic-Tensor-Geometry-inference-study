"""Independent dense budget scan. This numerical cross-check does not certify a sign."""
from collections import defaultdict
from decimal import localcontext
from functools import lru_cache
import numpy as np
from geometry import reference
from saved import read

SCALE = 10**13


@lru_cache(None)
def price(key):
    # Walk every bipartition of these sites independently at high precision.
    with localcontext() as ctx:
        ctx.prec = 70
        orig, lowered = reference(key)[0][:2]
        return round(orig*SCALE), round((orig-lowered)*SCALE)


def vector(counts, end):
    total = sum(price(t)[0]*n for t,n in counts.items())
    entries = sorted(((price(t)[1], n) for t,n in counts.items()), reverse=True)
    assert 0 < total < 2**63 and all(g > 0 for g, _ in entries)
    values, repeats = zip(*entries)
    expanded = np.repeat(np.asarray(values, dtype=np.int64), repeats)
    assert len(expanded) <= end and sum(g*n for g,n in entries) < total
    col = np.full(end+1, total, dtype=np.int64)
    col[1:len(expanded)+1] -= expanded.cumsum()
    col[len(expanded)+1:] = col[len(expanded)]
    return col


def check(matrix, spans):
    start = 0
    for r in spans:
        stop = int(r["stop"])+1
        assert start == int(r["start"]) and start < stop
        rank = np.asarray(list(map(int, r["competition_ranks"].split())))
        order = rank.argsort(kind="stable")
        assert (np.searchsorted(rank[order], rank)+1 == rank).all()
        part = matrix[start:stop]
        for i,j in zip(order, order[1:]):
            agreed = part[:,i] == part[:,j] if rank[i] == rank[j] else part[:,i] < part[:,j]
            if not agreed.all():
                raise ArithmeticError((r, i, j, start+int(np.flatnonzero(~agreed)[0])))
        start = stop
    assert start == len(matrix)


def dense(out, cases):
    intervals = defaultdict(list)
    table = read(out/"all_orders.csv")
    end = max(int(r["stop"]) for r in table)
    for r in table:
        intervals[r["panel"], int(r["case"]), r["method"]].append(r)
    for case, plans in cases:
        prefix = case["panel"], case["case"]
        h = np.asarray([p["hardware"] for p in plans], dtype=np.float64)
        h /= np.median(h)
        raw = np.stack([vector(p["counts"], end) for p in plans], axis=1)
        pure, mixed = (intervals.pop((*prefix, k)) for k in ("pure", "mixed"))
        for z in (raw, np.rint(raw/(SCALE//10**6))):
            check(z, pure)
            med = np.median(z, axis=1)
            check(z/med[:,None]+h, mixed)
    assert not intervals
    return dict(case_budgets=len(cases)*(end+1), complete_orders=4*len(cases)*(end+1),
                scale=SCALE, mismatches=0)
