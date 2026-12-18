"""Placement tables, exact output checks and comparisons against conventional path networks."""
from itertools import combinations, product
from math import log2
from io_utils import save, summary
from solver import (MODES, Contract, Price, compare, line_widths, optimum, path_capacity, placements,
                    witness)


def validate(n, contract, mask, sign):
    s, q = 1 << contract.b, 1 << contract.q
    z, l, g = witness(n, contract, mask, sign)
    assert sum(v*v for v in l.values()) <= (contract.mode in ("numerical", "joint"))
    assert all(v % (q*s) == 0 for v in g.values())
    assert not g or contract.mode in ("modular", "joint")
    assert contract.cap is None or max(map(abs, z.values())) <= s*contract.cap
    for word in product(range(contract.d), repeat=n):
        y = int(len(set(word)) == 1)
        num = z.get(word, 0)
        assert y*s == num+l.get(word, 0)+g.get(word, 0)
        if contract.b >= 2:
            # Only an entrywise lookup is covered. No half-integer ties here.
            assert ((num + s//2)//s) % q == y
        if mask != "base":
            # Independent construction of the direct sum from its local factors.
            a, b = ([v for v, axis in zip(word, mask) if axis == c] for c in ("0", "1"))
            u = (1 if set(a) == {0} else sign*s if set(a) == {1} else 0)
            v = (s if set(b) == {0} else sign if set(b) == {1} else 0)
            other = int(y and word[0] >= 2)
            assert num == u*v + s*other
    return len(z), max(map(abs, z.values()))


def order(px, qx):
    return "P" if px < qx else ("Q" if px > qx else "tie")


def comparisons(out):
    examples = [
        ("binary", 2, (0, 2, 4), (0, 1, 5), False),
        ("two_sites", 2, (0, 1), (0, 2), False),
        ("fixed_span", 2, (0, 2, 4), (0, 1, 4), False),
        ("sixteen", 16, (0, 51, 102), (0, 1, 103), False),
        ("objectives", 16, (0, 43, 86), (0, 1, 87), False),
        ("plane", 2, ((0, 0), (0, 6), (8, 0), (8, 6)),
         ((0, 0), (0, 5), (12, 0), (12, 5)), True),
    ]
    plans, decisions = [], []
    validations = 0
    for name, d, p, q, planar in examples:
        b = 2 if d == 2 else 26
        for mode in MODES:
            c = Contract(d, b, b, mode)
            scores, paths = [], []
            for tag, x in (("P", p), ("Q", q)):
                mask, price = optimum(x, c, planar)
                scores.append(price)
                path = None if planar else path_capacity(x, c)
                paths.append(path)
                menu = list(placements(x, c, planar))
                assert price == min((v for _, v in menu), key=lambda t: t.m)
                for plan, value in menu:
                    for sign in (-1, 1):
                        nz, maxnum = validate(len(x), c, plan, sign)
                        validations += d**len(x)
                    plans.append(dict(example=name, d=d, b=b, q=b, mode=mode, layout=tag,
                        sites=str(x), candidate=plan, support=nz, max_scaled=maxnum, W=value.w,
                        m=value.m, price=round(value.display(), 10), optimal=int(price == value),
                        chosen=int(plan == mask)))
            sc = order(compare(*scores), 0)
            tc = "" if planar else order(*paths)
            decisions.append(dict(example=name, d=d, b=b, q=b, mode=mode,
                price_P=round(scores[0].display(), 10), price_Q=round(scores[1].display(), 10),
                price_winner=sc,
                path_P="" if planar else round(log2(paths[0]), 10),
                path_Q="" if planar else round(log2(paths[1]), 10), path_winner=tc))
            if name in ("binary", "sixteen", "plane"):
                assert sc == ("Q" if mode == "joint" else "P")
            if name == "objectives":
                assert sc == "P" and tc == ("Q" if mode == "joint" else "P")
            if name == "two_sites":
                assert sc == tc == ("tie" if mode == "joint" else "P")
    save(out / "placements.csv", plans)
    save(out / "regimes.csv", decisions)
    return validations


def thresholds(out):
    records = []
    for d in (2, 3, 4, 8, 16):
        # At fixed positive integer span w the largest possible optimum among triples
        # occurs with closest distance floor(w/2). The next span costs least at gap 1.
        first = [None, None]
        for w in range(2, 140):
            p, q = (0, w//2, w), (0, 1, w+1)
            c = Contract(d)
            u, v = optimum(p, c)[1], optimum(q, c)[1]
            a, b = path_capacity(p, c), path_capacity(q, c)
            s, t = order(compare(u, v), 0), order(a, b)
            if s == "Q" and first[0] is None:
                first[0] = w
            if t == "Q" and first[1] is None:
                first[1] = w
            records.append(dict(d=d, w=w, min_P=w//2, min_Q=1,
                price_P=round(u.display(), 10), price_Q=round(v.display(), 10), price_winner=s,
                path_P=round(log2(a), 10), path_Q=round(log2(b), 10), path_winner=t))
            if None not in first:
                break
        assert None not in first
        yield str(d), dict(price=first[0], path=first[1])
    save(out / "minimal_spans.csv", records)


def controls(out):
    records = []
    for d in (2, 16):
        for q in (2, 4, 8, 26):
            for b in sorted({1, max(1, q-1), q}):
                for cap in (1, (1 << q)-1, 1 << q, None):
                    for mode in MODES:
                        c = Contract(d, b, q, mode, cap)
                        x = (0, 2, 4) if d == 2 else (0, 51, 102)
                        y = (0, 1, x[-1]+1)
                        a, z = (optimum(t, c)[1] for t in (x, y))
                        winner = order(compare(a, z), 0)
                        assert (winner == "Q") == (mode == "joint" and b == q and
                                                   (cap is None or cap >= 1 << q))
                        records.append(dict(d=d, b=b, q=q, mode=mode,
                            cap="unbounded" if cap is None else cap, winner=winner,
                            min_price_P=round(a.display(), 10), min_price_Q=round(z.display(), 10)))
    save(out / "precision.csv", records)
    return len(records)


def line_search(out):
    """Enumerate every partition. Compare to the separate sorted-gap optimizer."""
    records = []
    for n in range(2, 10):
        for d in (2, 16):
            c = Contract(d)
            tested = options = 0
            for rest in combinations(range(1, 11), n-1):
                pts = (0,) + rest
                choices = list(placements(pts, c))
                mask, val = optimum(pts, c)
                assert (mask, val) in choices
                assert val.m == min(t.m for _, t in choices)
                assert optimum(pts[::-1], c)[1] == val
                assert optimum(tuple(-2*x+7 for x in pts), c)[1] == Price(d, 2*val.w, 2*val.m)
                options += len(choices)
                tested += 1
            records.append(dict(sites=n, d=d, placements=tested, plans=options, disagreements=0))
    save(out / "line_search.csv", records)
    return sum(r["placements"] for r in records), sum(r["plans"] for r in records)


def run(out):
    v = comparisons(out)
    smallest = dict(thresholds(out))
    assert smallest["2"] == dict(price=4, path=4)
    assert smallest["16"] == dict(price=102, path=86)
    n = controls(out)
    lines, plans = line_search(out)
    result = dict(smallest_integer_spans=smallest, precision_rows=n, tensor_entries_checked=v,
                  line_cases=lines, line_candidates=plans)
    summary(out / "placements.json", result)
    return result
