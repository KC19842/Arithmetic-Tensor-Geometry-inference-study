"""Exhaustive integer budget orders, with interval proofs covering whole ranges."""
from collections import Counter, defaultdict
from functools import lru_cache
from geometry import UNIT, MICRO, rounded, save
from decisions import PAIRS, blend, blend_intervals, order, cmp

# Enlarge the bound by at least half a decimal micro-unit on each side.
PAD = (UNIT+2*MICRO-1)//(2*MICRO)


def certified(values, keys):
    """Competition ranks, with genuinely identical inputs tied in original order."""
    idx = order([a+b for a, b in values])
    result = [0]*len(values)
    for pos in range(1, len(idx)):
        a, b = idx[pos-1:pos+1]
        if keys[a] == keys[b]:
            assert values[a] == values[b]
            result[b] = result[a]
        elif values[a][1] < values[b][0]:
            result[b] = pos
        else:
            return None
    return tuple(result)


def ranking(v):
    sorted_values = sorted(v)
    return tuple(sorted_values.index(x) for x in v)


def signatures(h, curves, end, checks):
    groups = [tuple(sorted(c.counts.items())) for c in curves]
    paired = list(zip(h, groups))
    points = sorted(set.union(*(c.breakpoints for c in curves), {end}))

    @lru_cache(None)
    def test(j):
        checks["tested_endpoints"] += 1
        raw = [c.at(j) for c in curves]
        padded = [(a-PAD, b+PAD) for a, b in raw]
        a = certified(padded, groups)
        b = certified(blend_intervals(h, padded), paired)
        if a is not None and b is not None:
            return a, b
        return None

    def segment(left, right):
        x, y = test(left), test(right)
        if x is not None and x == y:
            # Lower and upper curves are affine within this range. The pure order
            # fixes the median pair. Cross-multiplied mixed differences are affine too.
            checks["affine_certificates"] += 1
            yield left, right, x, x
        elif left == right:
            checks["direct_points"] += 1
            raw = [c.at(left) for c in curves]
            a = certified(raw, groups)
            b = certified(blend_intervals(h, raw), paired)
            if a is None or b is None:
                raise ArithmeticError(f"Unresolved ordering at {left}")
            v = [rounded(z) for z in raw]
            r = ranking(v), ranking(blend(h, v))
            checks["rounding_differences"] += r != (a, b)
            yield left, right, (a, b), r
        else:
            mid = (left+right)//2
            yield from segment(left, mid)
            yield from segment(mid+1, right)

    cursor = 0
    for limit in points[1:]:
        for lo, hi, raw, six in segment(cursor, limit):
            assert lo == cursor and hi >= lo
            yield lo, hi, raw, six
            cursor = hi+1
    assert cursor == end+1


def compress(ranges, column, mode):
    merged = []
    for a, b, raw, six in ranges:
        assert raw == six, "Report raw and rounded orders separately if they ever differ"
        rank = six[column]
        if merged and merged[-1][2] == rank:
            merged[-1][1] = b
        else:
            merged.append([a, b, rank])
    return merged


def analyze(out, jobs):
    end = max(c.n for _, _, _, curves in jobs for c in curves)
    runs, summary, changes = [], [], []
    checks = Counter(tested_endpoints=0, affine_certificates=0, direct_points=0, rounding_differences=0)
    panels = {}
    for key, names, h, curves in jobs:
        spans = list(signatures(h, curves, end, checks))
        for column, mode in enumerate(("pure", "mixed")):
            rows = compress(spans, column, mode)
            ref = rows[0][2]
            original = order(ref)
            for a, b, rank in rows:
                o = order(rank)
                flips = [(i, j) for i, j in PAIRS if (rank[i]-rank[j])*(ref[i]-ref[j]) < 0]
                ties = sum((rank[i] == rank[j]) != (ref[i] == ref[j]) for i, j in PAIRS)
                runs.append(dict(**key, method=mode, start=a, stop=b, reversals=len(flips), changed_ties=ties,
                    changed=int(rank != ref), top1=int(o[0] != original[0]),
                    top3=int(set(o[:3]) != set(original[:3])), first=names[o[0]],
                    order=" ".join(names[j] for j in o), competition_ranks=" ".join(str(v+1) for v in rank)))
                for i, j in flips:
                    changes.append(dict(**key, method=mode, start=a, stop=b,
                        left=names[i], right=names[j], old_sign=cmp(ref[i],ref[j]), new_sign=cmp(rank[i],rank[j])))
    save(out/"all_orders.csv", runs)
    save(out/"reversals.csv", changes)
    for mode in ("pure", "mixed"):
        selected = [r for r in runs if r["method"] == mode]
        delta = defaultdict(Counter)
        cols = ("reversals", "changed_ties", "changed", "top1", "top3")
        for r in selected:
            for col in cols:
                delta[r["start"]][col] += r[col]
                delta[r["stop"]+1][col] -= r[col]
        active = Counter()
        steps = sorted(delta)
        data = []
        for pos, next_pos in zip(steps, steps[1:]):
            active.update(delta[pos])
            data.append(dict(method=mode, start=pos, stop=next_pos-1, **{v:active[v] for v in cols}))
        assert sum(r["stop"]-r["start"]+1 for r in data) == end+1
        assert sum(r["stop"]-r["start"]+1 for r in selected) == (end+1)*len(jobs)
        summary.extend(data)
        info = dict(unique_reversed_pairs=len({(r["panel"], r["case"], r["left"], r["right"])
                                             for r in changes if r["method"] == mode}))
        for col in cols:
            events = [r for r in data if r[col]]
            info[col] = dict(first=events[0]["start"] if events else None,
                             max=max(r[col] for r in data),
                             peak_start=max(data, key=lambda r:r[col])["start"] if events else None,
                             final=data[-1][col])
        for col in ("changed", "top1", "top3"):
            info[col]["ever"] = len({(r["panel"],r["case"]) for r in selected if r[col]})
        panels[mode] = info
    save(out/"budget_ranges.csv", summary)
    return dict(maximum=end, cases=len(jobs), orders=len(runs), pair_intervals=len(changes),
                validation=dict(checks), by_method=panels)
