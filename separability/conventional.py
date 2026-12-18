"""Matched conventional baseline. No invocation of an ATG inequality to choose a plan.

Try a rank-one completion on two symbols. Infer feasibility from the 2x2 determinant,
then score each explicit construction with the ordinary Euclidean direct-sum law.
"""
from itertools import combinations, product
from io_utils import save, summary


def complete(d, b, q, mode, cap):
    s, modulus = 1 << b, 1 << (b+q)
    if mode != "joint":
        return None
    # The original diagonal entries remain s. Assign one grid step to the first
    # off-diagonal. The determinant fixes the other entry, including its sign.
    for a in (1, -1):
        other, rem = divmod(s*s, a)
        if rem == 0 and other % modulus == 0 and (cap is None or abs(other) <= s*cap):
            return a, other
    return None


def plan(points, d, b, q, mode, cap=None, planar=False):
    from solver import Price, planar_width
    width = planar_width if planar else lambda x: max(x)-min(x)
    w = width(points)
    # The direct-sum law is increasing in the sum of the component widths.
    best = w
    if complete(d, b, q, mode, cap) is not None:
        for subset in product([True, False], repeat=len(points)-1):
            if all(subset):
                continue
            labels = (True,)+subset
            g = [p for p, t in zip(points, labels) if t]
            h = [p for p, t in zip(points, labels) if not t]
            best = min(best, width(g)+width(h))
    return Price(d, w, best)


def run(out):
    from solver import MODES, Contract, optimum
    rows = []
    for d, b, q in ((2, 1, 1), (2, 2, 2), (3, 2, 3), (4, 3, 3), (16, 5, 26), (16, 26, 26)):
        for cap in (None, (1 << q)-1):
            for mode in MODES:
                n = split = 0
                for size in range(2, 7):
                    for suffix in combinations(range(1, 9), size-1):
                        points = (0,)+suffix
                        prediction = plan(points, d, b, q, mode, cap)
                        assert prediction == optimum(points, Contract(d, b, q, mode, cap))[1]
                        split += prediction.m < prediction.w
                        n += 1
                for x, y in ((6, 8), (5, 12), (7, 24), (9, 40)):
                    points = ((0, 0), (x, 0), (x, y), (0, y))
                    prediction = plan(points, d, b, q, mode, cap, True)
                    assert prediction == optimum(points, Contract(d, b, q, mode, cap), True)[1]
                    split += prediction.m < prediction.w
                    n += 1
                rows.append(dict(d=d, b=b, q=q, cap=cap if cap is not None else "unbounded",
                                 mode=mode, cases=n, better_than_base=split, price_differences=0))
    save(out / "completion.csv", rows)
    result = dict(cases=sum(r["cases"] for r in rows),
                  better_than_base=sum(r["better_than_base"] for r in rows), price_differences=0)
    summary(out / "completion.json", result)
    return result
