"""Certified logical prices for the finite V6 placement alphabet.

Coordinates use integer sixteenths. Intervals use integers in units of 2^-92.
The two-error permission here is independent for each formal label.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(1, str(ROOT/"separability"))
from bounds import lg, ln_segment
from io_utils import save

UNIT = 1 << 92
MICRO = 10**6
LOG15 = lg(15)
LN2 = ln_segment(F(2))
COPY = (12, 1, 1)


def ceil(n, d):
    return (n+d-1)//d


def scaled(lo, hi):
    return (lo*UNIT).__floor__(), (hi*UNIT).__ceil__()


def decimal_pair(t):
    # Outward intervals for the public table at 18 decimal places.
    k = 10**18
    return tuple(f"{v//k}.{v%k:018}" for v in (t[0]*k//UNIT, ceil(t[1]*k, UNIT)))


def rounded(t):
    lo, hi = t
    assert 0 <= lo <= hi
    a, b = (round(F(i*MICRO, UNIT)) for i in (lo, hi))
    if a != b:
        raise ArithmeticError("Uncertified six-place rounding")
    return a


def terminal_heights(warps, mask):
    return tuple((16*i+8)//warps-8 for i in range(warps) if mask >> i & 1)


@lru_cache(None)
def distance(d, y):
    n = (d*d+y*y)*UNIT**2
    r = isqrt(n)
    return r, r+int(r*r != n)


def width(d, y):
    lo, hi = y[0], y[-1]
    a, b = distance(d, lo), distance(d, hi)
    return ((a[0]+b[0]+(hi-lo)*UNIT)//32, ceil(a[1]+b[1]+(hi-lo)*UNIT, 32))


def split(d, y):
    """Source alone, or with a prefix/suffix of sorted consumers."""
    span = (y[-1]-y[0])*(UNIT//16)
    options = [(span, span)]
    for order in (y, tuple(-v for v in y[::-1])):
        for j in range(1, len(order)):
            extra = (order[-1]-order[j])*(UNIT//16)
            options.append(tuple(z+extra for z in width(d, order[:j])))
    return tuple(map(min, zip(*options)))


def exponent(x, upper):
    """exp(x/UNIT)*UNIT for 0<=x<=UNIT, rounded outward."""
    assert 0 <= x <= UNIT
    term = total = UNIT
    for i in range(1, 33):
        term = ceil(term*x, i*UNIT) if upper else term*x//(i*UNIT)
        total += term
    assert 3*UNIT < factorial(33)
    return total+int(upper)


@lru_cache(None)
def coefficient(w, m):
    a = (F(m[0], w[1])*LN2[0]*UNIT).__floor__()
    b = (F(m[1], w[0])*LN2[1]*UNIT).__ceil__()
    lo = lg(14+F(exponent(a, False), UNIT))[0]
    hi = lg(14+F(exponent(b, True), UNIT))[1]
    return lo, hi


@lru_cache(None)
def evaluate(key):
    """Base price, best split, and an endpoint interpolation evaluated at the same sites."""
    d, n, mask = key
    y = terminal_heights(n, mask)
    w = width(d, y)
    m = split(d, y)
    original = 4*w[0], 4*w[1]
    a, b = coefficient(w, m)
    mixed = (w[0]*a).__floor__(), (w[1]*b).__ceil__()
    # This third formula is only a conventional control on noncollinear layouts.
    chord = ((w[0]*LOG15[0]+m[0]*(4-LOG15[1])).__floor__(),
             (w[1]*LOG15[1]+m[1]*(4-LOG15[0])).__ceil__())
    assert mixed[1] < original[0] and mixed[0] <= chord[1]
    return original, mixed, chord, w, m


def reference(key):
    """Independent full bipartition enumeration and high-precision numerical check."""
    d, n, mask = key
    points = [(D(d)/16, D(0))] + [(D(0), (D(i)+D(".5"))/n-D(".5"))
                                    for i in range(n) if mask >> i & 1]

    def hull(group):
        if len(group) == 1:
            return D(0)
        p = sorted(group)
        if p[0][0] == p[-1][0]:
            return p[-1][1]-p[0][1]
        # All but the last point lie on x=0. Walk the closed convex hull.
        loop = p + [p[0]]
        return sum(((x-u)**2+(y-v)**2).sqrt()
                   for (x, y), (u, v) in zip(loop, loop[1:]))/2

    w = hull(points)
    values = []
    for bits in range((1 << (len(points)-1))-1):
        u, v = points[:1], []
        for i, p in enumerate(points[1:]):
            (u if bits >> i & 1 else v).append(p)
        values.append(hull(u)+hull(v))
    m = min(values)
    lg2 = D(2).ln()
    a = w*((D(14)+(lg2*m/w).exp()).ln()/lg2)
    linear = (w-m)*D(15).ln()/lg2 + 4*m
    return (4*w, a, linear, w, m), len(values)


def catalog(out):
    keys = [COPY] + [(d, n, mask) for d, n in ((16, 2), (16, 4), (16, 8), (4, 8))
                     for mask in range(1, 1 << n)]
    data = []
    with localcontext() as ctx:
        ctx.prec = 80
        for i, key in enumerate(keys):
            d, n, mask = key
            ref, count = reference(key)
            costs = evaluate(key)
            row = dict(id=i, offset_16=d, warps=n, mask=mask, splits=count)
            for name, t, value in zip(("base", "joint", "chord", "W", "m"), costs, ref, strict=True):
                # The Decimal path is an independent check, not the ordering oracle.
                assert D(t[0])/UNIT-D("1e-72") <= value <= D(t[1])/UNIT+D("1e-72")
                assert t[1]-t[0] < 500
                row[name+"_lo"], row[name+"_hi"] = decimal_pair(t)
            data.append(row)
    save(out/"catalog.csv", data)
    return {key: i for i, key in enumerate(keys)}, sum(r["splits"] for r in data)
