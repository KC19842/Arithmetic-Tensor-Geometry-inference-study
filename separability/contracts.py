"""Exact checks for the 16-symbol decoded identity and the larger-budget line example."""
from fractions import Fraction as F
from itertools import product
from math import log2, isqrt
import numpy as np
from io_utils import save, summary
from bounds import lg
from rank import rank_lift, rank_real, cycle
from readout import D, Q

S = 32


def robust_rank(b, q, d, k):
    """Outward rounding of the rank lower bound in 'A rank bound with two errors'."""
    scale = 1 << 110
    eps2 = F(k, d*(1 << (2*b)))
    assert 0 <= eps2 < 1
    v = eps2/(1-eps2)
    root = isqrt((scale*scale*v.numerator)//v.denominator)
    a, z = F(root, scale), F(root+1, scale)
    assert a*a <= v < z*z
    left = d*(1-eps2)*(q-lg(1+z)[1])/(q+b)
    right = d*(1-eps2)*(q-lg(1+a)[0])/(q+b)
    assert left.__ceil__() == right.__ceil__()
    return left, right, left.__ceil__()


def certify(out):
    # Uniform vector decoder implies K<=32. The direct ATG application needs
    # only elementary comparisons once eps^2 is at most 1/512.
    assert F(21, 20)**10 < 2
    assert 511 > 20**2
    assert 16*F(511, 512)*(26-F(1, 10))/31 > 13
    # Independent exact Hadamard estimate. A row of 32I+R has at most
    # one +1 and one -1. Its squared norm is at most 33^2+1.
    assert (33**2+1)**16 < (1 << (31*3))**2
    # Check the extremal argument for every single scaled coefficient including ties.
    for b in range(1, 6):
        s = 1 << b
        options = [r for r in range(-s//2, s//2)
                   if all(((x*r+s//2)//s) % Q == 0 for x in range(16))]
        assert options == ([0] if b < 5 else [-1, 0, 1])
    rows = []
    for b, k, name, exact in [(2, 13, "quarter", 15), (5, 12, "two_chains", 14),
                              (5, 17, "branching_budget_uncapped", 14),
                              (5, 32, "all_digit_vectors_uncapped", 14),
                              (26, 1, "one_step", 15)]:
        low, high, bound = robust_rank(b, 26, 16, k)
        assert high-low < F(1, 10**22) and bound <= exact
        rows.append(dict(contract=name, d=16, q=26, b=b, K=k, ATG_display=round(float(low), 12),
                         ATG_rank_floor=bound, exact_min_rank=exact))
    save(out / "rank_bounds.csv", rows)
    return len(rows)


def path(out):
    # Every component of the projected residual with energy <=12 has at most
    # 12 off/diagonal unit entries in squared units. The real Gram determinant
    # bound uses exp(12/32+12/(2*32^2)) < 2 by log(2)>1/2.
    assert F(12, 32)+F(12, 2*32**2) < F(1, 2)
    for h in range(1, 17):
        r = (31*h+4)//5
        assert r-1 >= 6*h
    y = np.zeros((D, D, D), dtype=np.int64)
    idx = np.arange(D)
    y[idx, idx, idx] = S
    plans = []
    for name, pts in (("P", (0, 21, 42)), ("Q", (0, 1, 43))):
        _, u, w = pts
        for mode in ("exact", "numerical", "modular", "joint"):
            selected = []
            for first, second in product(range(3), repeat=2):
                allowed = first+second <= (2 if mode == "joint" else 0)
                if not allowed:
                    continue
                z = y.copy()
                offset = 0
                for axis, count in enumerate((first, second)):
                    for _ in range(count):
                        a = np.asarray(cycle(7, 5, 26), dtype=np.int64)
                        a -= np.eye(7, dtype=np.int64)*S
                        for i, j in zip(*np.nonzero(a)):
                            index = ([i, j, j] if axis == 0 else [i, i, j])
                            z[tuple(int(t)+offset for t in index)] += a[i, j]
                        offset += 7
                r = (z-y+Q*S//2) % (Q*S) - Q*S//2
                assert int((r*r).sum()) == 6*(first+second)
                assert np.array_equal(((z+S//2)//S) % Q, y//S)
                ranks = []
                for axis in (0, 2):
                    a = np.moveaxis(z, axis, 0).reshape(D, -1)
                    live = a[:, np.any(a != 0, axis=0)].tolist()
                    ranks.append(rank_real(live))
                    assert ranks[-1] == rank_lift(live, Q*S)
                assert ranks == [D-first, D-second]
                # Each row of every one-site contraction sees at most one signed unit of R.
                for axis in range(3):
                    flat = np.moveaxis(r, axis, -1).reshape(-1, D)
                    assert np.max(np.abs(flat).sum(axis=1))*15 < S//2
                cap = ranks[0]**u * ranks[1]**(w-u)
                selected.append((cap, first, second, ranks))
            for cap, i, j, ranks in selected:
                plans.append(dict(plan=name, mode=mode, span=w, inner=u, left_drops=i, right_drops=j,
                                  rank_1=ranks[0], rank_2=ranks[1], K=6*(i+j), capacity=cap,
                                  price=round(log2(cap), 12), best=int(cap == min(selected)[0])))
            assert min(selected)[0] == (D**min(u, w-u) * (D-2)**max(u, w-u)
                                         if mode == "joint" else D**w)
    winners = {(r["plan"], r["mode"]): r["capacity"] for r in plans if r["best"]}
    for mode in ("exact", "numerical", "modular", "joint"):
        assert (winners["P", mode] > winners["Q", mode]) == (mode == "joint")
    save(out / "path_plans.csv", plans)
    return len(plans)


def run(out):
    result = dict(rank_bounds=certify(out), exact_path_plans=path(out),
                  all_digit_vectors_min_rank=14, exact_predecoder_min_rank=16)
    summary(out / "contracts.json", result)
    return result
