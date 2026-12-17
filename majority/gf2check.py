"""Independent parity check for one fixed majority bank, standard library only.

On a set of active positions the bank block modulo two has entries

    [S and T disjoint] [|S| + |T| <= p].

It is the sum of coefficients through degree p in the tensor power of
U(x) = [[1,x],[x,0]]. Coordinates of weight > p are zero rows and columns.
More generally a factor of weight w uses U(x^w).

Three equal factors of weight w split by a constant change of basis into

    U(x^w) tensor U(x^(2w))  and  two copies of x^(2w) U(x^w).

Indeed let V have basis e0,e1. In V tensor-cubed, the four sums of basis
words of a given Hamming weight form an invariant symmetric subspace.
Sending a word to its commutative monomial maps this space isomorphically
onto homogeneous cubics, since 1,3,3,1 are odd. The cubics have basis
e_i e_j^2. Squaring in characteristic two squares the matrix entries, so
on cubics the action is U(x^w) tensor U(x^(2w)). The other two summands
insert e0 tensor e1 + e1 tensor e0 at positions (1,2) or (2,3), leaving
one free factor. That alternating pair transforms by the determinant,
x^(2w). At weights 1 and 2 the three basis columns are 111, 110, 011 up
to permutation. These are independent over GF(2), proving a direct sum.

All basis changes are independent of x, so coefficient summation respects
the decomposition. Scalar powers shift the cutoff. Repeated splitting
leaves at most two copies of each weight and the ranks add. This computes
the exact GF(2) rank of the chosen bank. It gives no optimum over all
two-bank decompositions or over arbitrary real factors.
"""
from collections import Counter
from functools import lru_cache
from math import comb


@lru_cache(None)
def _split(weights):
    """Return terminal (weights, polynomial shift, multiplicity) triples."""
    for w, count in Counter(weights).items():
        if count >= 3:
            rest = list(weights)
            rest.remove(w)
            rest.remove(w)
            result = Counter()
            for child, shift, mult in _split(tuple(sorted(rest + [2*w]))):
                result[child, shift] += mult
            for child, shift, mult in _split(tuple(rest)):
                result[child, shift + 2*w] += 2*mult
            return tuple((child, shift, m) for (child, shift), m in result.items())
    return ((weights, 0, 1),)


@lru_cache(None)
def _rank(weights, cutoff):
    """Bit-packed row elimination of a weighted disjointness block."""
    if cutoff < 0:
        return 0
    sums = [0]
    for w in weights:
        sums += [s+w for s in sums]
    active = [(mask, s) for mask, s in enumerate(sums) if s <= cutoff]
    basis = {}
    for row_mask, u in active:
        row = sum(1 << j for j, (mask, v) in enumerate(active)
                  if (row_mask & mask) == 0 and u + v <= cutoff)
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def block_rank(a, p):
    """Rank for a active bits and leftover degree p."""
    parts = _split((1,)*a)
    assert sum(m * (1 << len(ws)) for ws, _, m in parts) == 1 << a
    assert all(sum(ws) + shift == a for ws, shift, _ in parts)
    return sum(m * _rank(ws, p-shift) for ws, shift, m in parts)


def parity(n):
    """Return the fixed majority bank width modulo two for odd n."""
    if type(n) is not int or n < 1 or n % 2 == 0:
        raise ValueError('Expected a positive odd number of bits')
    threshold = (n+1)//2
    return sum(comb(n, a) * (1 << (n-a)) * block_rank(a, a-threshold)
               for a in range(threshold, n+1))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable checks.')
    for a in range(1, 11):
        for p in range(a+1):
            assert block_rank(a, p) == _rank((1,)*a, p)
    expected = [1, 8, 66, 576, 4846, 44528, 377496, 3572224, 30319246,
                292082480, 2495375828]
    for n, k in zip(range(1, 22, 2), expected):
        width = parity(n)
        assert width == k
        print(n, width)
    print('All 65 small block checks and 11 width regressions passed.')
