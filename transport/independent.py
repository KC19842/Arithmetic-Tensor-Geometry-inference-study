"""Check the small-alphabet lemma independently, then change encoder bases and test minors."""
from itertools import combinations_with_replacement, combinations
from math import gcd, prod
from random import Random
from pathlib import Path
import sys
import numpy as np
from bounds import D, M, S, Q, HADAMARD, save
from codec import Chain

sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "separability"))
from height import det
from rank import rank_real


def check_small():
    # No sum-of-coefficients pruning here. Enumerate the whole primitive box.
    groups = {w: [] for w in range(4, 8)}
    seen = 0
    for t in range(1, 9):
        for a in combinations_with_replacement(range(1, 9), t):
            if gcd(*a) != 1:
                continue
            seen += 1
            reachable = {0}
            for v in a:
                reachable = {x+v*i for x in reachable for i in range(16)}
                if len(reachable) > 128:
                    break
            for w in groups:
                if len(reachable) <= 1 << w:
                    groups[w].append(sum(v*v for v in a))
    assert [len(v) for v in groups.values()] == [1, 2, 7, 52]
    assert [max(v) for v in groups.values()] == [1, 2, 10, 50]
    return seen


def complete(columns, count):
    """Find a nonzero full minor by column elimination using exact integer row ops."""
    a = [list(row) for row in columns]
    pivots = []
    for j in range(count):
        k = len(pivots)
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        for i in range(k+1, len(a)):
            p, v = a[k][j], a[i][j]
            if v:
                g = gcd(p, v)
                a[i] = [(x*p-y*v)//g for x, y in zip(a[i], a[k])]
        pivots.append(j)
    return pivots


def stack_check(small, base, h):
    # Pick complementary B rows independently of the sorted-width search.
    rows = small+base
    indices = complete(zip(*rows), len(rows))
    assert len(indices) == D and indices[:len(small)] == list(range(len(small)))
    mat = [rows[i] for i in indices]
    minor = abs(det(mat))
    assert minor > 0 and minor % (M**h) == 0
    assert minor**2 <= HADAMARD**(D-len(small))*prod(sum(a*a for a in v) for v in small)


def test_case(rows, b, n, h, name):
    norm = [[int(a)//gcd(*row) for a in row] for row in rows]
    assert rank_real(norm) == D-h and rank_real(norm+n) == D-h
    low = [v for v in norm if sum(x*x for x in v) < HADAMARD]
    stack_check(low, b, h)
    # All primitive rows whose interval cost is at most eight.
    small = [v for v in norm if sum(abs(x) for x in v) <= 17]
    k = len(small)
    isolated = D-7*h
    assert k <= h+isolated
    assert all(all(row[i+7*t] == 0 for t in range(h) for i in range(5)) for row in small)
    projected = [[row[5+7*t] for t in range(h)]+row[7*h:] for row in small]
    pivots = complete(projected, h+isolated)
    assert len(pivots) == k
    value = abs(det([[row[j] for j in pivots] for row in projected])) if k else 1
    assert value and value % S**max(0, k-isolated) == 0
    raw = sum((15*sum(map(abs, v))).bit_length() for v in norm)
    assert raw >= 64+26*h
    return dict(drops=h, basis=name, short_rows=k, projected_minor=value,
                divisor=S**max(0, k-isolated), interval_bits=raw)


def alternate(h):
    # Couple each path to one of the isolated symbols, changing the kernel.
    c = Chain(h)
    n = c.U @ c.V
    v = []
    for t in range(h):
        i, a = 7*t, 7*h+t
        n[a, i] = -M
        v.extend(c.V[6*t:6*t+5].tolist())
        u, w = [0]*D, [0]*D
        u[i+5], u[a] = 2, 1
        w[i+6], w[a] = 1, -16
        v.extend([u, w])
    for a in range(8*h, D):
        row = [0]*D
        row[a] = 1
        v.append(row)
    return v, n.tolist()


def run(out):
    rng = Random(74589)
    tested = []
    for h in (1, 2):
        c = Chain(h)
        full = c.U @ c.V
        base = ((full+M//2) % M - M//2).tolist()
        for name, (original, n) in (("plain", (c.V.tolist(), full.tolist())),
                                    ("coupled", alternate(h))):
            assert ((np.asarray(n)+M//2) % M - M//2).tolist() == base
            for trial in range(33):
                rows = [v.copy() for v in original]
                for _ in range(trial):
                    i, j = rng.sample(range(len(rows)), 2)
                    factor = rng.choice((-2, -1, 1, 2))
                    rows[i] = [a+factor*b for a, b in zip(rows[i], rows[j])]
                tested.append(test_case(rows, base, n, h, f"{name}_{trial}"))
    save(out / "basis_checks.csv", tested)
    return dict(encoder_bases=len(tested), small_primitive_patterns=check_small())
