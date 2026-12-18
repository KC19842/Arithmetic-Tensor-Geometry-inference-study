"""Cofactor obstruction for minimum-energy rank 14. Exact integer arithmetic."""
from itertools import product
from random import Random
from io_utils import save, summary
from rank import cycle, rank_real

S = 32
M = 1 << 31
UNIT = M*S*S


def det(a):
    """Fraction-free elimination, with row pivoting."""
    x = [row[:] for row in a]
    sign = prev = 1
    for j in range(len(x)-1):
        if not x[j][j]:
            pivot = next((i for i in range(j+1, len(x)) if x[i][j]), None)
            if pivot is None:
                return 0
            x[j], x[pivot] = x[pivot], x[j]
            sign = -sign
        a = x[j][j]
        for i in range(j+1, len(x)):
            b = x[i][j]
            for k in range(j+1, len(x)):
                n = a*x[i][k]-b*x[j][k]
                x[i][k], rem = divmod(n, prev)
                assert rem == 0
        prev = a
    return sign*x[-1][-1]


def cofactor(a):
    # Remove the terminal row and initial column of the first directed path.
    return det([row[1:] for i, row in enumerate(a) if i != 6])


def run(out):
    assert S**9 == 16*UNIT and M*M % (S*UNIT) == 0
    # A component with two lost ranks would need at least 13 vertices.
    # In a 13-vertex oriented tree a length >=6 forces a cofactor below 2^31.
    assert 5*12 < 2*31 <= 5*13 and 5*(13-6-1) < 31
    rng = Random(90037)
    total = {}
    for signs in product((-1, 1), repeat=12):
        a = [[S*int(i == j) for j in range(16)] for i in range(16)]
        for p, v in enumerate(signs):
            i = p if p < 6 else p+1
            a[i][i+1] = v
        # A dense bounded test lift for every sign pattern. The proof in RANK.md
        # handles all choices of H. Tests include a larger set than signed int32.
        h = [[rng.choice((-1, 0, 1)) for _ in range(16)] for _ in range(16)]
        n = [[x+M*y for x, y in zip(u, v)] for u, v in zip(a, h)]
        c, rem = divmod(cofactor(n), UNIT)
        assert not rem and c % S and (c % S - 16)**2 == h[13][7]**2
        key = h[13][7], c % S
        total[key] = total.get(key, 0)+1
    # Exact complementary height in the attaining two-chain lift.
    hit = cycle(16, 5, 26, 2)
    assert cofactor(hit) == 0 and rank_real(hit) == 14 and max(abs(t) for r in hit for t in r) == 16*M
    save(out / "cofactors.csv", [dict(corner=h, normalized_mod32=c, cases=n)
                                 for (h, c), n in sorted(total.items())])
    data = dict(sign_patterns=sum(total.values()), zero_residues=0, sharp_scaled_max=16*M)
    summary(out / "height.json", data)
    return data
