"""CPU-only synthetic validation, independent of any neural timing."""
from datetime import datetime, timezone
import json
import math
from pathlib import Path

import numpy as np

if __package__:
    from .geometry import half_perimeter, wire_cost, product_cost
    from .arithmetic import retrieval_test as test, restricted_rank, rectangle
else:
    from geometry import half_perimeter, wire_cost, product_cost
    from arithmetic import retrieval_test as test, restricted_rank, rectangle


def validate():
    rows = []
    def check(group, name, actual, expected):
        if isinstance(actual, np.generic):
            actual = actual.item()
        ok = (math.isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-12)
              if isinstance(expected, float) else actual == expected)
        rows.append(dict(group=group, name=name, observed=actual, expected=expected, passed=ok))
        if not ok:
            raise AssertionError(rows[-1])

    p = [(0,0),(1,0),(.5,math.sqrt(3)/2)]
    check("placement", "Unit segment, one bit", wire_cost(p[:2],2), 1.)
    check("placement", "Third site at midpoint", wire_cost(p[:2]+[(.5,0)],2), 1.)
    check("placement", "Third site at equilateral apex", wire_cost(p,2), 1.5)
    check("placement", "Rotated and translated triangle", wire_cost([(4-y,5+x) for x,y in p],2), 1.5)
    check("placement", "Scaled by three", wire_cost([(3*x,3*y) for x,y in p],2), 4.5)
    check("placement", "Interior and repeated points do not affect hull",
          wire_cost(p+p+[(.5,.2)],2), 1.5)
    check("negative", "Coincident placements", wire_cost([(1,2),(1,2)],64), 0.)
    check("negative", "Trivial alphabet", wire_cost(p,1), 0.)
    check("dimensions", "Eight choices on triangle", wire_cost(p,8), 4.5)
    check("dimensions", "Independent segment and triangle", product_cost([(p[:2],4),(p,8)]), 6.5)

    # True tensor powers, regrouping the local indices by site, yield D(2**k).
    Y = np.zeros((2,2,2), dtype=np.int64)
    Y[0,0,0] = Y[1,1,1] = 1
    T = Y
    for k in (1,2,3,4):
        if k > 1:
            T = np.kron(T, Y)
        D = np.zeros((2**k,)*3, dtype=np.int64)
        i = np.arange(2**k)
        D[i,i,i] = 1
        check("powers", f"Kronecker power {k} equals grouped diagonal", np.array_equal(T,D), True)
        check("powers", f"Cost at power {k}", product_cost([(p,2)],power=k), wire_cost(p,T.shape[0]))
    check("negative", "Four repeated evaluations keep one output's shape",
          list(np.stack([Y]*4).shape), [4,2,2,2])
    check("negative", "Stacked calls differ from fourth tensor power", np.stack([Y]*4).shape == T.shape, False)

    # ATG introduction, lines 284–313. Rank via disjoint nonzero row supports.
    d = 64
    Y, U = np.zeros((2,d,d,d), dtype=np.float64)
    i = np.arange(d)
    Y[i,i,i] = 1
    i = i[1:]
    U[0,i,i] = U[i,0,i] = U[i,i,0] = 1
    for name, arr in (("shared label", Y), ("little CW", U)):
        for axis in range(3):
            mat = np.moveaxis(arr,axis,0).reshape(d,-1)
            gram = mat @ mat.T
            full = np.array_equal(gram,np.diag(gram.diagonal())) and np.all(gram.diagonal()>0)
            check("rank control", f"{name} cut {axis} has rank 64", full, True)
    full_price = wire_cost(p,d)
    ceiling = wire_cost(p[:2],d-1) + half_perimeter(p)*math.log2(3)
    check("rank control", "CW upper price lies strictly below target", ceiling < full_price, True)
    Z = np.zeros_like(Y)
    i = np.arange(16)
    Z[i,i,i] = 1
    cosine = np.vdot(Z,Y)/(np.linalg.norm(Z)*np.linalg.norm(Y))
    check("correlation", "Retaining 16 of 64 diagonal entries saturates Theorem 8.3",
          wire_cost(p,16)+half_perimeter(p)*math.log2(cosine**-2), full_price)

    # Explicit fixed-point output table, prior to and after unsigned wrapping.
    target = np.eye(16).reshape((4,)*4)
    grid = np.rint((1.06*target+8)*16).astype(np.int64)
    pre = grid/16
    correction = ((grid % 128)-grid)/16
    small = target-pre-correction
    check("two errors", "Raw score lies on 2^-4 grid", np.equal(pre*16,grid).all(), True)
    check("two errors", "Correction divisible by 2^3", np.equal(correction%8,0).all(), True)
    check("two errors", "Both corrections nonzero", bool(np.any(small) and np.any(correction)), True)
    check("two errors", "Target decomposes into pre-wrap score and both errors",
          np.array_equal(target,pre+small+correction), True)
    check("two errors", "Post-wrap relative error", np.linalg.norm(small)/np.linalg.norm(target), .0625)
    check("negative", "Saturation does not preserve the modulus",
          np.equal((np.minimum(grid,127)-grid)%128,0).all(), False)
    check("negative", "Only one grid parameter is invalid", _reject_partial_grid(), True)

    # Large alphabets below are symbolic. No d^4 arrays are allocated.
    curve = []
    for n in (4,12,20,21,24,32):
        m = 2**n
        item = test(n,m,m,.3)
        exact_gap = max(0., n*(math.sqrt(2)-(1+math.sqrt(3))/2)-1)
        check("rectangle", f"{n} bits, square closed-form gap",item["normalized_gap"],exact_gap)
        check("rectangle", f"{n} bits, rank bound inconclusive", item["rank_floor"], 0.)
        curve.append(item)
    check("correlation", "24-bit relative error 0.30 excluded", curve[-2]["excluded"], True)
    check("negative", "24-bit relative error 0.33 undecided", test(24,2**24,2**24,.33)["excluded"], False)
    check("negative", "Full-width first bank admits identity", test(4,256,1,0)["excluded"], False)
    check("rectangle", "Interchange unequal banks", rectangle(24,2**20,2**24)["normalized_gap"],
          rectangle(24,2**24,2**20)["normalized_gap"])
    check("rank control", "Integer slicing compared with exhaustive search", restricted_rank(6,13,2),
          math.sqrt(1-min((a+b*r*r)/(64*r) for a,b in [(13,2),(2,13)] for r in range(1,65))))
    modular = [test(32,2**32,2**32,t,b=b,q=q)
               for t,b,q in [(.01,1,31),(.02,1,31),(.01,1,7),(.01,0,7),(.5,1,31)]]
    check("modular", "1% error at b=1 q=31 excluded", modular[0]["excluded"], True)
    check("modular", "2% error at b=1 q=31 undecided", modular[1]["excluded"], False)
    check("modular", "Reducing q to 7 removes the exclusion", modular[2]["excluded"], False)
    check("modular", "Integer grid recovers the exclusion at q=7", modular[3]["excluded"], True)
    check("negative", "Nonpositive theta disables the test", modular[4]["applicable"], False)
    return dict(completed_utc=datetime.now(timezone.utc).isoformat(), passed=len(rows), tests=rows,
                rectangle_curve=curve, modular=modular, triangle=dict(target=full_price, cw_upper=ceiling),
                caveat="Checks validate formulas and predicates, not the preprint proofs or a GPU cost mapping.")


def _reject_partial_grid():
    try:
        test(4,1,1,.01,b=1)
    except ValueError:
        return True
    return False


if __name__ == "__main__":
    result = validate()
    path = Path(__file__).resolve().parent/"results"/"math.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf-8")
    print(f"{result['passed']} synthetic checks passed, {result['completed_utc']}")
