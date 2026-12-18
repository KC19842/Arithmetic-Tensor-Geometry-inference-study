"""Independent finite checks. No spectral formula, simulated hardware or timing oracle.

Each integer vector n is S*Z. The column order is lexicographic in the tensor indices.
A cut matrix is a flattening with one site on the left.
"""
from itertools import product, combinations
import numpy as np
from io_utils import save, summary


def target(k, s):
    t = np.zeros(2**k, dtype=np.int64)
    t[0] = t[-1] = s
    return t


def ranks(values, k):
    """Exact minors, used only for tiny bounded integers. One rank per singleton cut."""
    assert np.max(abs(values)) < 1 << 30
    arr = values.reshape((-1,) + (2,)*k)
    cols = 1 << (k-1)
    i, j = np.array(list(combinations(range(cols), 2))).T
    out = []
    for pos in range(k):
        r = np.moveaxis(arr, pos+1, 1).reshape(-1, 2, cols)
        det = r[:, 0, i]*r[:, 1, j] - r[:, 1, i]*r[:, 0, j]
        out.append(np.any(r != 0, axis=(1, 2)).astype(int) + np.any(det != 0, axis=1))
    return np.stack(out, axis=1)


def residue_rank(matrix, modulus):
    """Minimum rank among ALL integer lifts of this 2 x m residue matrix.

    Divide common factors of two out of the matrix and modulus. At an odd pivot
    a rank-one lift exists iff the residual second row is a multiple of the first
    modulo the reduced modulus. Use arbitrary-precision integer operations.
    """
    a, b = ([int(x) % modulus for x in row] for row in matrix)
    if not any(a+b):
        return 0
    while all(v % 2 == 0 for v in a+b):
        a, b = [v//2 for v in a], [v//2 for v in b]
        modulus //= 2
    if not any(v % 2 for v in a):
        a, b = b, a
    j = next(i for i, v in enumerate(a) if v % 2)
    return 1 if all((a[j]*v-b[j]*u) % modulus == 0 for u, v in zip(a, b)) else 2


def cut_floors(n, k, modulus):
    arr = n.reshape((2,)*k)
    return [residue_rank(np.moveaxis(arr, i, 0).reshape(2, -1), modulus) for i in range(k)]


def check_all_residues(k):
    """Two independent routes. Direct enumeration of all u*v and a pivot criterion."""
    m = 4
    cols = 1 << (k-1)
    outer = set()
    for u in product(range(m), repeat=2):
        for v in product(range(m), repeat=cols):
            outer.add(tuple(a*b % m for a in u for b in v))
    y = target(k, 2)
    nearby = set()
    for r in product(range(m), repeat=2*cols):
        floor = residue_rank((r[:cols], r[cols:]), m)
        assert floor == (0 if not any(r) else (1 if r in outer else 2))
        centered = tuple((x-int(v)+2) % m - 2 for x, v in zip(r, y))
        if sum(x*x for x in centered) <= 1:
            nearby.add(centered)
    assert len(nearby) == 1 + 2*(1 << k)
    return dict(sites=k, modulus=m, residues=m**(2*cols), outer_products=m**(2+cols),
                distinct_rank_at_most_one=len(outer), feasible_residues=len(nearby))


def residuals(n):
    yield np.zeros(n, dtype=np.int64)
    for i in range(n):
        for sign in (-1, 1):
            r = np.zeros(n, dtype=np.int64)
            r[i] = sign
            yield r


def exhaustive(out):
    stats = [check_all_residues(k) for k in (2, 3)]
    rows, winners = [], []
    for k in (2, 3):
        shifts = np.array(list(product((-1, 0, 1), repeat=2**k)), dtype=np.int64)
        # Include b > q as a separate extension in these binary cases.
        for b, q in ((1, 1), (2, 2), (2, 3), (3, 2), (3, 3), (4, 1), (4, 6)):
            s, m = 1 << b, 1 << (b+q)
            y = target(k, s)
            for mode in ("exact", "numerical", "modular", "joint"):
                errors = mode in ("numerical", "joint")
                wrap = mode in ("modular", "joint")
                best = {}
                for r in (residuals(y.size) if errors else [np.zeros_like(y)]):
                    base = y + r
                    # Include +/- S in addition to +/- 2^q for b > q.
                    scale = max(1, 1 << max(b-q, 0))
                    candidates = base[None, :]
                    if wrap:
                        candidates = base + shifts*m*scale
                    actual = ranks(candidates, k)
                    floors = cut_floors(base, k, m) if wrap else list(actual[0])
                    matches = np.flatnonzero(np.all(actual == floors, axis=1))
                    assert len(matches) and np.all(actual >= floors)
                    i = int(matches[np.argmin(np.max(abs(candidates[matches]), axis=1))])
                    hit = candidates[i]
                    assert np.max(abs(r)) <= 1 and (r @ r) <= int(errors)
                    assert not np.any((hit-y-r) % m) and (wrap or not np.any(hit-y-r))
                    encoding = " ".join(map(str, hit))
                    rows.append(dict(sites=k, b=b, q=q, mode=mode, perturbation=" ".join(map(str, r)),
                                     cut_ranks=" ".join(map(str, floors)), searched=len(actual),
                                     optimal_lifts_in_box=len(matches), S_times_Z=encoding))
                    cases = [("I", (1,))] if k == 2 else [("P", (2, 2)), ("Q", (1, 4))]
                    for label, gaps in cases:
                        price = gaps[0]*(floors[0]-1)
                        if k == 3:
                            price += gaps[1]*(floors[-1]-1)
                        if label not in best or price < best[label][0]:
                            best[label] = int(price), encoding
                for label, (cost, z) in best.items():
                    reduced = mode == "joint" and b >= q
                    goal = ({"I": 0, "P": 2, "Q": 1} if reduced else {"I": 1, "P": 4, "Q": 5})
                    assert cost == goal[label]
                    winners.append(dict(sites=k, b=b, q=q, mode=mode, plan=label,
                                        minimum_wire_cost=cost, S_times_Z=z))
    save(out / "small_residues.csv", rows)
    save(out / "small_optima.csv", winners)
    result = dict(pivot_check=stats, rows=len(rows), exact_rank_evaluations=sum(r["searched"] for r in rows),
                  optima=len(winners), unattained_joint_cut_floors=0)
    summary(out / "small.json", result)
    return result
