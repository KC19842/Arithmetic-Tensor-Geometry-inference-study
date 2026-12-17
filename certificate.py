"""Conditional lower bounds for a specific two-bank address table.

Target Y[i,j,k,l] = [i=k][j=l], d=2**bits labels per field. Candidate X is
the sum of one rank-m matrix in ij|kl order and one rank-v matrix in il|jk
order. Widths are upper bounds. A zero floor means no exclusion.

References and derivations are in ATG.md. No ATG result is assumed for
unstructured PyTorch inference, arbitrary input distributions or top-1 error.
"""
import math
from functools import lru_cache


def _integer(name, x, lo, hi):
    if type(x) is not int or not lo <= x <= hi:
        raise ValueError(f"{name} must be an integer in [{lo}, {hi}]")


def _check(bits, m, v):
    _integer("bits", bits, 1, 128)
    _integer("m", m, 1, 1 << 256)
    _integer("v", v, 1, 1 << 256)


def _floor(x):
    # Leave a numerical guard around inconclusive and near-boundary cases.
    # These floating-point calculations are not interval proofs.
    return math.sqrt(max(0.0, x - 1e-12))


def _gap(bits, m, v):
    """Lower bound on (w(Y) - P(X))/Delta for one rectangle."""
    d2 = 1 << (2*bits)
    if max(m, v) >= d2:
        return 0.0
    a = math.log2(m) / (2*bits)
    b = math.log2(v) / (2*bits)
    if a*a + b*b >= 1.0:
        return 0.0
    phi, psi = math.acos(a), math.asin(b)
    tau = (phi+psi)/2
    delta = 2*(math.cos(tau)+math.sin(tau))
    # Both branches have the same price upper bound at the midpoint.
    # The sum of the branches costs at most one more shared bit.
    return max(0.0, 4*bits*(1-math.cos((phi-psi)/2))/delta - 1 - 1e-12)


def real_bound(bits, m, v):
    """ATG correlation lower bound for relative Frobenius error, no wrapping."""
    _check(bits, m, v)
    return _floor(-math.expm1(-_gap(bits, m, v)*math.log(2.0)))


def rank_bound(bits, m, v):
    """Ordinary restricted-matrix rank bound, optimized in both directions."""
    _check(bits, m, v)
    d = 1 << bits
    def ratio(a, b):
        # Minimize (a+b*r*r)/(d*r) at an integer near sqrt(a/b).
        r = min(d, max(1, math.isqrt(a//b)))
        return min((a+b*k*k)/(d*k) for k in (r, min(d, r+1)))
    return _floor(1 - min(ratio(m, v), ratio(v, m)))


def modular_test(bits, m, v, b, q, tolerance):
    """Test pre-wrap grid 2**(-b) and lifts in 2**q Z, using ATG 8.1.

    A positive margin rejects the proposed tolerance. A nonpositive result
    says nothing about feasibility. Does not apply to ordinary GPU floats.
    """
    _check(bits, m, v)
    _integer("b", b, 0, 4096)
    _integer("q", q, 1, 4096)
    if not isinstance(tolerance, (float,int)) or not 0 <= tolerance < 1:
        raise ValueError("Use a relative error in [0,1).")
    alpha = math.log1p(3*tolerance)/math.log(2.0)
    beta = b/(b+q)
    theta = 1-alpha-beta
    gap = _gap(bits, m, v)
    margin = 0.0
    if theta > 0 and gap > 0:
        entropy = -sum(x*math.log2(x) for x in (theta, alpha, beta) if x > 0)
        margin = theta*gap-entropy-1e-12
    return dict(bits=bits, m=m, v=v, b=b, q=q, tolerance=tolerance,
                theta=theta, gap=gap, margin=margin, excluded=margin > 0)


def tensor_product_bound(tile_bits, tiles, r, s):
    """Extra classical rank filter only for product-form banks across tiles."""
    _integer("tile_bits", tile_bits, 1, 128)
    _integer("tiles", tiles, 1, 128//tile_bits)
    size = 1 << (2*tile_bits)
    _integer("r", r, 1, size)
    _integer("s", s, 1, size)
    # Select ij|kl in j tiles and il|jk in the rest. Each Y tile
    # is a permutation in both flattenings. X has rank at most the sum.
    fraction = min((r/size)**j + (s/size)**(tiles-j) for j in range(tiles+1))
    return _floor(1-fraction)


def screen(bits, m, v, tolerance, *, use_atg=True, product=None):
    """Test a complete score-table error budget before allocating GPU work.

    Only supply product=(tile_bits, tiles, r, s) if each whole bank is a
    tensor product of local banks with those caps. No threshold is rounded up.
    """
    _check(bits, m, v)
    if not isinstance(tolerance, (float,int)) or not 0 <= tolerance < 1:
        raise ValueError("Use a relative error in [0,1).")
    def result(test, floor):
        return dict(excluded=floor > tolerance + 1e-10, reason=test, floor=floor)
    best = result("restricted rank", rank_bound(bits, m, v))
    if best["excluded"]:
        return best
    if product is not None:
        t, k, r, s = product
        floor = tensor_product_bound(t, k, r, s)
        if t*k != bits or r**k != m or s**k != v:
            raise ValueError("The tile specification must match the global field and widths.")
        if floor > best["floor"]:
            best = result("mixed rank", floor)
        if best["excluded"]:
            return best
    if use_atg:
        floor = real_bound(bits, m, v)
        if floor > best["floor"]:
            best = result("ATG correlation", floor)
    if not best["excluded"]:
        best["reason"] = "inconclusive"
    return best
