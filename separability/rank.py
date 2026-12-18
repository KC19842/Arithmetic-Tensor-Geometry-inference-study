"""Independent conventional linear algebra for dyadic matrix lifts. CPU only."""
from fractions import Fraction as F
from itertools import combinations, product
from io_utils import save, summary


def rank_real(a):
    """Exact rational rank of integer matrices."""
    x = [list(map(F, row)) for row in a]
    r = 0
    for j in range(len(x[0])):
        pivot = next((i for i in range(r, len(x)) if x[i][j]), None)
        if pivot is None:
            continue
        x[pivot], x[r] = x[r], x[pivot]
        for i in range(r+1, len(x)):
            if x[i][j]:
                v = x[i][j]/x[r][j]
                x[i] = [a-v*b for a, b in zip(x[i], x[r])]
        r += 1
    return r


def rank_lift(a, modulus):
    """Min rank of an integer lift. Eliminate unit multiples of powers of two."""
    if modulus < 2 or modulus & (modulus-1):
        raise ValueError("Expected power of two")
    x = [[int(v) % modulus for v in row] for row in a]
    r = 0
    while x and x[0]:
        p, i, j = min(((v & -v, i, j) for i, row in enumerate(x)
                       for j, v in enumerate(row) if v), default=(0, 0, 0))
        if not p:
            break
        x[0], x[i] = x[i], x[0]
        inv = pow(x[0][j]//p, -1, modulus)
        lead = [(v*inv) % modulus for v in x[0]]
        # Lead pivot p divides the entire trailing block. Row and column
        # elimination over the residue ring leaves the indicated smaller block.
        x = [[(v-(row[j]//p)*lead[k]) % modulus for k, v in enumerate(row) if k != j]
             for row in x[1:]]
        r += 1
    return r


def shell(size, budget):
    """Every integer vector with squared Euclidean norm exactly budget."""
    if budget == 0:
        yield (0,)*size
    elif size:
        for v in range(-budget, budget+1):
            if v*v <= budget:
                for rest in shell(size-1, budget-v*v):
                    yield (v,)+rest


def path_residual(v, d):
    edges = {divmod(i, d) for i, a in enumerate(v) if a}
    if any(abs(a) > 1 for a in v) or not edges:
        return False
    src, dst = (set(t) for t in zip(*edges))
    if len(src-dst) != 1 or len(src) != len(edges) or len(dst) != len(edges):
        return False
    i, = src-dst
    count = 0
    next_node = dict(edges)
    while i in next_node:
        i = next_node[i]
        count += 1
    return count == len(edges)


def exhaustive(out):
    cases = ((2, 1, 3, (1, 2, 3)), (2, 2, 15, (1, 2, 3, 4)),
             (2, 3, 63, (1, 2, 3, 4, 5)), (3, 1, 3, (1, 2, 3, 4)),
             (3, 2, 4, (2, 3, 4, 5)), (4, 1, 3, (2, 3, 4)), (4, 2, 3, (5, 6, 7)))
    rows = []
    from small import residue_rank
    for d, b, cap, qs in cases:
        s = 1 << b
        for k in range(cap+1):
            counts = {q: [0]*(d+1) for q in qs}
            for v in shell(d*d, k):
                a = [[s*(i == j)+v[i*d+j] for j in range(d)] for i in range(d)]
                for q in qs:
                    m = 1 << (q+b)
                    r = rank_lift(a, m)
                    if d == 2:
                        assert r == residue_rank(a, m)
                    counts[q][d-r] += 1
                    steps = (q+b-1)//b
                    assert (d-r)*steps <= k
                    if k == steps:
                        assert (r < d) == path_residual(v, d)
            for q, h in counts.items():
                rows.append(dict(d=d, b=b, q=q, K=k, residuals=sum(h), min_rank=d-max(
                    j for j, count in enumerate(h) if count), can_drop=sum(h[1:]), can_drop_two=sum(h[2:])))
    save(out / "rank_shells.csv", rows)
    return sum(row["residuals"] for row in rows)


def matrix(d, s, edges):
    a = [[s*int(i == j) for j in range(d)] for i in range(d)]
    for i, j, v in edges:
        assert i != j and a[i][j] == 0
        a[i][j] = v
    return a


def cycle(d, b, q, count=1):
    """Minimum-energy disjoint rank drops when enough labels exist."""
    t, s = (q+b-1)//b, 1 << b
    if count*(t+1) > d or t*count >= s*s:
        raise ValueError("Need enough disjoint symbols and squared error strictly below one")
    edges = []
    for i in range(count):
        start = i*(t+1)
        edges += [(j, j+1, 1) for j in range(start, start+t)]
    a = matrix(d, s, edges)
    for i in range(count):
        pos = i*(t+1)
        a[pos+t][pos] = (-1)**(t+1)*s**(t+1)
    return a


def scans(out):
    cases = []
    for d in (2, 4, 8, 16, 32):
        for b in (1, 2, 3, 4, 5, 6, 8, 13, 26):
            for q in (1, 2, 3, 4, 8, 13, 26):
                t = (q+b-1)//b
                s, m = 1 << b, 1 << (q+b)
                for count in range(1, min(d//(t+1), (s*s-1)//t)+1):
                    a = cycle(d, b, q, count)
                    rank = rank_real(a)
                    assert rank == rank_lift(a, m) == d-count
                    r = [int((a[i][j] - s*(i == j)+m//2) % m)-m//2
                         for i, j in product(range(d), repeat=2)]
                    assert sum(v*v for v in r) == t*count
                    assert rank_real([[a[i][j]-r[i*d+j] for j in range(d)] for i in range(d)]) == d
                    if b >= 2:
                        assert all((x+s//2)//s % (1 << q) == (i == j)
                                   for i, row in enumerate(a) for j, x in enumerate(row))
                    cases.append(dict(d=d, b=b, q=q, steps=t, drops=count, energy=count*t, rank=rank,
                        max_scaled=max(abs(v) for row in a for v in row), tie_free=int(b >= 2)))
    save(out / "cycles.csv", cases)
    return len(cases)


def run(out):
    value = dict(exhaustive_residual_contracts=exhaustive(out), cycle_checks=scans(out))
    summary(out / "rank.json", value)
    return value
