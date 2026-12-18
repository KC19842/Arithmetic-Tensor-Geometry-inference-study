"""Candidate orders under a model change. No captured duration is an input."""
from bisect import bisect_left
from collections import Counter
from itertools import combinations
from geometry import evaluate, rounded, UNIT, MICRO, save

PAIRS = list(combinations(range(10), 2))
BUDGETS = (0, 1, 4, 16, 64, 256, 1024, 4096, 8192, 16384, 24576, 65536, 131072, None)


def cmp(a, b):
    return int(a > b)-int(a < b)


def order(col):
    return sorted(range(10), key=lambda i: col[i])


def median2(col):
    a = sorted(col)
    return a[4]+a[5]


def blend(h, z):
    # Proportional to h/median(h)+z/median(z), even when the two columns
    # use different units. No division or second rounding.
    mh, mz = median2(h), median2(z)
    return [a*mz + b*mh for a, b in zip(h, z)]


class Curve:
    """Bounds for a sum of independent label costs, with at most j changed labels."""

    def __init__(self, counts, prices=evaluate):
        self.counts = counts
        self.n = sum(counts.values())
        self.base = tuple(sum(v*prices(t)[0][k] for t, v in counts.items()) for k in (0, 1))
        self.final = tuple(sum(v*prices(t)[1][k] for t, v in counts.items()) for k in (0, 1))
        self.chord = tuple(sum(v*prices(t)[2][k] for t, v in counts.items()) for k in (0, 1))
        self.pieces = []
        self.breakpoints = {0}
        for k in (0, 1):
            # For a lower estimate on remaining cost take the largest upper gains.
            gains = Counter()
            for t, v in counts.items():
                o, a = prices(t)[:2]
                g = o[1-k]-a[k]
                assert g > 0
                gains[g] += v
            end, value, slope = [], [], []
            total, cost = 0, self.base[k]
            for g, count in sorted(gains.items(), reverse=True):
                cost -= g*count
                total += count
                end.append(total)
                value.append(cost)
                slope.append(g)
            self.pieces.append((end, value, slope))
            self.breakpoints.update(end)
        assert self.at(0) == self.base
        assert self.at(self.n)[0] <= self.final[0] <= self.final[1] <= self.at(self.n)[1]

    def at(self, j):
        if j is None:
            return self.final
        assert j >= 0
        values = []
        for end, value, slope in self.pieces:
            t = bisect_left(end, min(j, self.n))
            values.append(value[t]+(end[t]-min(j, self.n))*slope[t])
        return tuple(values)


def compare_intervals(left, right, identical=False):
    if left[1] < right[0]:
        return -1
    if left[0] > right[1]:
        return 1
    return 0 if identical else None


def blend_intervals(h, values):
    mh = median2(h)
    med = [median2([p[k] for p in values]) for k in (0, 1)]
    return [(hh*med[0]+v[0]*mh, hh*med[1]+v[1]*mh) for hh, v in zip(h, values)]


def flipped(before, after):
    return [(i,j) for i,j in PAIRS if (before[i]-before[j])*(after[i]-after[j]) < 0]


def update(counts, ref, new):
    old_order, new_order = order(ref), order(new)
    nflip = len(flipped(ref, new))
    other = sum((ref[i] == ref[j]) != (new[i] == new[j]) for i,j in PAIRS)
    counts["pairs"] += len(PAIRS)
    counts["reversals"] += nflip
    counts["changed_ties"] += other
    counts["cases"] += 1
    counts["order_changes"] += old_order != new_order
    counts["top1_changes"] += old_order[0] != new_order[0]
    counts["top3_changes"] += set(old_order[:3]) != set(new_order[:3])
    return nflip


def run(out, cases):
    candidates, pairs, moves, stats = [], [], [], {}
    work = []
    for case, plans in cases:
        key = dict(panel=case["panel"], case=case["case"])
        curves = [Curve(p["counts"]) for p in plans]
        h = [p["hardware"] for p in plans]
        names = [p["name"] for p in plans]
        base = [rounded(c.base) for c in curves]
        full = [rounded(c.final) for c in curves]
        chord = [rounded(c.chord) for c in curves]
        ref = blend(h, base)
        assert base == [p["geometry"] for p in plans]
        assert [order(base).index(i)+1 for i in range(10)] == [p["g_rank"] for p in plans]
        assert [order(ref).index(i)+1 for i in range(10)] == [p["h_rank"] for p in plans]
        cols = dict(base=base, joint=full, chord=chord, mixed_base=ref,
                    mixed_joint=blend(h, full), mixed_chord=blend(h, chord))
        for i, c in enumerate(curves):
            candidates.append(dict(**key, plan=names[i], labels=c.n,
                direct=sum(v for t,v in c.counts.items() if t[0] == 16),
                local=sum(v for t,v in c.counts.items() if t[0] == 4),
                copies=sum(v for t,v in c.counts.items() if t[0] == 12),
                hardware=h[i]/MICRO, base=base[i]/MICRO, joint=full[i]/MICRO, chord=chord[i]/MICRO,
                **{label+"_rank":order(v).index(i)+1 for label, v in cols.items()}))
        for i, j in PAIRS:
            signs = {label:cmp(v[i],v[j]) for label, v in cols.items()}
            pairs.append(dict(**key,left=names[i],right=names[j],**signs))
        for budget in (*BUDGETS, "chord", "joint_vs_chord"):
            if budget in ("chord", "joint_vs_chord"):
                curr, prev = chord, (full if budget == "joint_vs_chord" else base)
            else:
                curr, prev = [rounded(c.at(budget)) for c in curves], base
                assert budget is not None or curr == full
            label = "all" if budget is None else str(budget)
            for kind, a, b in (("pure", prev, curr), ("mixed", blend(h, prev), blend(h, curr))):
                stats_key = kind, label
                changes = update(stats.setdefault(stats_key, Counter()), a, b)
                oa, ob = order(a), order(b)
                if oa != ob:
                    moves.append(dict(**case,method=kind,budget=label,flips=changes,first=int(oa[0]!=ob[0]),
                        shortlist=int(set(oa[:3])!=set(ob[:3])),before=" ".join(names[l] for l in oa),
                        after=" ".join(names[l] for l in ob)))
        work.append((key, names, h, curves))
    assert len(candidates)==1700 and len(pairs)==7650
    totals = [dict(method=k[0], budget=k[1], **cnt) for k, cnt in stats.items()]
    save(out/"candidates.csv", candidates)
    save(out/"pairs.csv", pairs)
    save(out/"changed_orders.csv", moves)
    save(out/"ablation.csv", totals)
    return work, totals
