"""Exact comparisons for one shared label with at most one grid step of total error.

No accelerator, learned cost model or timing input. The proofs and limits are in PROOF.md.
All placements use integer length units. A uniform change of unit preserves the order.
"""
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations
from math import isqrt, log2
from typing import NamedTuple

MODES = ("exact", "numerical", "modular", "joint")


@dataclass(frozen=True)
class Contract:
    d: int = 2
    b: int = 2
    q: int = 2
    mode: str = "joint"
    cap: int | None = None

    def __post_init__(self):
        if any(type(t) is not int for t in (self.d, self.b, self.q)):
            raise TypeError("d, b, q must be integers")
        if self.d < 2 or min(self.b, self.q) < 1 or self.mode not in MODES:
            raise ValueError("Require d >= 2, b,q >= 1 and a known mode")
        if self.cap is not None and (type(self.cap) is not int or self.cap < 1):
            raise ValueError("Absolute coefficient cap must be a positive integer")
        if self.mode == "joint" and self.b > self.q:
            raise ValueError("General spectral optimum is proved only for b <= q. See small.py for binary cases.")

    @property
    def can_split(self):
        return (self.mode == "joint" and self.b == self.q
                and (self.cap is None or self.cap >= 1 << self.q))


def split_masks(n):
    # Exactly one representative per unordered nontrivial bipartition.
    for mask in range(1, (1 << n)-1, 2):
        yield tuple((mask >> i) & 1 for i in range(n))


def line_widths(points):
    x = tuple(points)
    if len(x) < 2 or any(type(i) is not int for i in x) or len(set(x)) != len(x):
        raise ValueError("Use at least two distinct integer coordinates")
    return max(x) - min(x)


def planar_width(points):
    """Half perimeter via a strict convex hull. Reject inexact integer length units."""
    a = sorted(set(points))
    if len(a) != len(points) or not a or any(len(p) != 2 or any(type(v) is not int for v in p) for p in a):
        raise ValueError("Use distinct integer coordinate pairs")
    if len(a) == 1:
        return 0

    def half(seq):
        out = []
        for x, y in seq:
            while len(out) >= 2:
                (a, b), (c, d) = out[-2:]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                out.pop()
            out.append((x, y))
        return out[:-1]

    hull = half(a) + half(reversed(a))
    length = 0
    for (x, y), (u, v) in zip(hull, hull[1:] + hull[:1]):
        r = (x-u)**2 + (y-v)**2
        s = isqrt(r)
        if s*s != r:
            raise ValueError("Only integer edge lengths are supported by this exact evaluator")
        length += s
    if length % 2:
        raise ValueError("Double the coordinate unit to clear a half-integer width")
    return length // 2


class Price(NamedTuple):
    # log2 of (d-2 + 2^(m/w))^w. m=w also represents the unsplit option.
    d: int
    w: int
    m: int

    def display(self):
        return self.m if self.d == 2 else self.w * log2(self.d-2 + 2**(self.m/self.w))

    @lru_cache(maxsize=4096)
    def bounds(self, bits):
        """Return integer lower, upper and denominator for 2^price."""
        d, w, m = self
        if min(w, d-1) < 1 or m < 0:
            raise ValueError("Invalid dimensions")
        if d == 2:
            return 1 << m, 1 << m, 1
        if m % w == 0:
            t = (d-2 + (1 << (m//w)))**w
            return t, t, 1
        scale = 1 << bits
        target = 1 << (bits*w + m)
        lo, hi = scale, (1 << (m//w+1))*scale
        while lo + 1 < hi:
            mid = (lo+hi)//2
            if mid**w <= target:
                lo = mid
            else:
                hi = mid
        base = (d-2)*scale
        return (base+lo)**w, (base+hi)**w, scale**w


def compare(left, right):
    """Return -1, 0, 1. No floating-point tie decisions."""
    if left == right:
        return 0
    if left[:2] == right[:2]:
        return (left.m > right.m) - (left.m < right.m)
    for bits in (48, 96, 192, 384):
        a, b, s = left.bounds(bits)
        c, e, t = right.bounds(bits)
        if b*t < c*s:
            return -1
        if a*t > e*s:
            return 1
        if a == b and c == e and a*t == c*s:
            return 0
    raise ArithmeticError("Overlapping intervals. No ordering certified.")


def placements(points, contract, planar=False):
    """Return the attainable base plan and one best-priced lift per split when available."""
    width = planar_width if planar else lambda a: (line_widths(a) if len(a) != 1 else 0)
    if len(points) < 2:
        raise ValueError("Need at least two distinct sites")
    w = width(points)
    yield "base", Price(contract.d, w, w)
    if not contract.can_split:
        return
    for c in split_masks(len(points)):
        m = sum(width([p for p, bit in zip(points, c) if bit == flag]) for flag in (0, 1))
        yield "".join(map(str, c)), Price(contract.d, w, m)


def optimum(points, contract, planar=False):
    """For a line only the largest gap is needed. Keep the base on ties."""
    if planar:
        return min(placements(points, contract, True), key=lambda r: r[1].m)
    w = line_widths(points)
    if not contract.can_split:
        return "base", Price(contract.d, w, w)
    order = sorted(points)
    gap, pos = max((v-u, -u) for u, v in zip(order, order[1:]))
    bits = [int(v <= -pos) for v in points]
    mask = "".join(str(int(a == bits[0])) for a in bits)
    return mask, Price(contract.d, w, w-gap)


def path_capacity(points, contract):
    """Conventional minimum product of bond dimensions raised to integer edge lengths."""
    x = sorted(points)
    w = line_widths(x)
    g = max(b-a for a, b in zip(x, x[1:])) if contract.can_split else 0
    return contract.d**(w-g) * (contract.d-1)**g


def witness(n, contract, mask="base", sign=1):
    """Sparse integer S*Z, S*L, S*G. Positive or negative corrections both work."""
    if n < 2 or sign not in (-1, 1):
        raise ValueError("Invalid witness")
    s = 1 << contract.b
    z = {(i,)*n: s for i in range(contract.d)}
    l, g = {}, {}
    if mask != "base":
        if not contract.can_split or len(mask) != n or set(mask) != set("01"):
            raise ValueError("No such split in this contract")
        c = tuple(map(int, mask))
        rev = tuple(1-x for x in c)
        z[c], z[rev] = sign, sign*s*s
        l[c], g[rev] = -sign, -sign*s*s
    return z, l, g
