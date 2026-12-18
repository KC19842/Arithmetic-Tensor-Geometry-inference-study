"""Theorem 8.1 numerical bounds versus attainable prices. Certify direction using fractions."""
from fractions import Fraction as F
from functools import lru_cache
import sys
from io_utils import ROOT, save, summary

sys.path.insert(0, str(ROOT / "planning"))
from prices import modular_lower, exact_price

SCALE = 1 << 104


def below(x):
    return F((x*SCALE).__floor__(), SCALE)


def above(x):
    return -below(-x)


@lru_cache(None)
def ln_segment(x):
    """For 1 <= x <= 2, ln x = 2 sum t^(2j+1)/(2j+1). Bound the positive tail."""
    assert 1 <= x <= 2
    t = (x-1)/(x+1)
    terms = 38
    v = 2*sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    tail = 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return below(v), above(v+tail)


@lru_cache(None)
def lg(x):
    x = F(x)
    assert x > 0
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    while x < 1:
        x *= 2
        k -= 1
    a, b = ln_segment(x)
    c, d = ln_segment(F(2))
    return k + below(a/d), k + above(b/c)


def certificate(w, delta, eps, b, q):
    """Enclose the unclipped entropy coefficient and the clipped score. Here chi=0."""
    lo, hi = lg(1+3*eps)
    beta = F(b, b+q)
    t = (1-beta-hi, 1-beta-lo)
    if t[1] <= 0:
        return None
    if t[0] <= 0:
        raise ArithmeticError("Need more precision for theta")
    left = right = F(0)
    for u, v in (t, (lo, hi), (beta, beta)):
        if v:
            assert u > 0
            left += u*lg(1/v)[0]
            right += v*lg(1/u)[1]
    c, d = below(left/t[1]), above(right/t[0])
    lower, upper = max(0, w-d*delta), max(0, w-c*delta)
    assert upper-lower < F(1, 10**23)
    assert abs(float(lower)-modular_lower(w, delta, float(eps), b, q)) < 1e-10
    return c, d, lower, upper


def outward(x, upper=False):
    # Decimal output rounded outwards to keep enclosures machine-readable.
    fac = 10**15
    z = (x*fac).__ceil__() if upper else (x*fac).__floor__()
    return f"{z//fac}.{z%fac:015}"


def run(out):
    rows = []
    for fixture, jobs in (("chain", [(10, 3), (12, 6)]), ("single16", [(408, 102), (412, 103)])):
        q = 26
        b = 4 if fixture == "chain" else 26
        for mode in ("exact", "modular", "numerical", "joint"):
            eps = F(1, 4 << b) if mode in ("numerical", "joint") else F(0)
            use_b = b if mode == "joint" else 0
            # For the chain the four-by-four shared labels have 16 entries of unit weight.
            # Change two distinct nonzero weights, retaining an invertible diagonal map at B.
            if fixture == "chain":
                s = 1 << b
                y = [s]*16
                l = [int(bool(eps))]+[0]*15
                g = [0, (s << q) if mode in ("modular", "joint") else 0]+[0]*14
                z = [a-v-w for a, v, w in zip(y, l, g)]
                assert all(z) and sum(t*t for t in l) == (4*s*eps)**2
                assert all(v % (s << q) == 0 for v in g)
            scores = []
            for name, (w, delta) in zip("PQ", jobs):
                c, d, lo, hi = certificate(w, delta, eps, use_b, q)
                scores.append((lo, hi))
                if mode in ("exact", "modular"):
                    assert lo == hi == exact_price(w)
                rows.append(dict(family=fixture, plan=name, mode=mode, w=w, delta=delta,
                    eps=str(eps), effective_b=use_b, q=q, penalty_lo=outward(c), penalty_hi=outward(d, True),
                    lower_at_least=outward(lo), lower_at_most=outward(hi, True)))
            p, qscore = scores
            if fixture == "chain" and mode == "joint":
                assert 0 < qscore[0] <= qscore[1] < p[0]
            else:
                assert 0 < p[0] <= p[1] < qscore[0]
    save(out / "lower_estimates.csv", rows)
    # Tightening b matters when the actual representative is integral.
    loose = certificate(10, 3, F(0), 4, 26)
    assert loose[3] < 10 and certificate(10, 3, F(0), 0, 26)[2] == 10
    assert certificate(1, 1, F(1, 2), 2, 2) is None
    assert modular_lower(1, 1, .5, 2, 2) is None
    assert modular_lower(1, 1, .01, 10, 10) == 0
    # A positive offset can change a median-normalized mixture despite identical pure order.
    # Geometry [4,5] and hardware [11,8] favor candidate 2. Subtracting 3 from both
    # geometry entries puts the first candidate ahead after normalization.
    assert F(4-5, 1)/F(9, 2) + F(11-8, 1)/F(19, 2) > 0
    assert F(1-2, 1)/F(3, 2) + F(11-8, 1)/F(19, 2) < 0
    result = dict(enclosures=len(rows), chain_lower_reversal=True, chain_actual_reversal=False,
                  label16_lower_reversal=False, label16_optimal_reversal=True,
                  median_offset_counterexample=True)
    summary(out / "bounds.json", result)
    return result
