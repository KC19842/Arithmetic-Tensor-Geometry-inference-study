"""ATG §§5,8 specialized to the two-bank construction of Feng §14.

Input contracts are hypotheses about the full tensor, not properties inferred
from a sample. A failed exclusion gives no feasibility guarantee. Floating
point comparisons use margins, not rigorous interval certification.
"""
import math

if __package__:
    from .geometry import half_perimeter, product_cost
else:
    from geometry import half_perimeter, product_cost


def _integer(x, low, high):
    if type(x) is not int or not low <= x <= high:
        raise ValueError(f"Expected an integer in [{low},{high}].")


def _dims(bits, m, v):
    _integer(bits, 1, 128)
    _integer(m, 1, 1 << 256)
    _integer(v, 1, 1 << 256)
    return 1 << bits


def restricted_rank(bits, m, v):
    """Real-score baseline, Feng Eq. (14.3). Invalid after modular lifting."""
    d = _dims(bits, m, v)

    def fraction(a, b):
        r = max(1, min(d, math.isqrt(a//b)))
        return min((a + b*k*k)/(d*k) for k in {r, min(r+1, d)})

    return math.sqrt(max(0, 1-min(fraction(m,v), fraction(v,m))))


def rectangle(bits, m, v):
    """Two internal sites per branch and one shared selector, Feng Eq. 14.5."""
    d = _dims(bits, m, v)
    a, b = (math.log2(z)/(2*bits) for z in (m, v))
    if a*a+b*b >= 1:
        return dict(normalized_gap=0., reason="Outside the positive-gap rectangle construction.")
    phi, psi = math.acos(a), math.asin(b)
    angle = (phi+psi)/2
    c, s = math.cos(angle), math.sin(angle)
    x = c - s*a/math.sin(phi)
    y = s - c*b/math.cos(psi)
    A, B, C, D = (c,s), (c,-s), (-c,-s), (-c,s)
    w = product_cost([([A,C],d), ([B,D],d)])
    width = half_perimeter([A,B,C,D])
    # The center gathers all four outer labels at cost w, so K_L=K_G=0.
    bank1 = product_cost([([p,t],d) for p,t in zip((A,B,C,D),[(x,0)]*2+[(-x,0)]*2)]
                         + [([(x,0),(-x,0)],m)])
    bank2 = product_cost([([p,t],d) for p,t in zip((A,D,B,C),[(0,y)]*2+[(0,-y)]*2)]
                         + [([(0,y),(0,-y)],v)])
    gap = max(0., (w-max(bank1, bank2)-width)/width)
    return dict(target_price=w, width=width, branches=[bank1, bank2],
                normalized_gap=gap, center_excess=0.0)


def two_error(normalized_gap, tolerance, b, q):
    """Eq. 14.6 with χ=0, base 2. Positive safe margin excludes the threshold.

    Requires Y=Z+L+G with Z on the 2^-b grid and G in 2^q Z entrywise.
    The normalized gap is a lower bound on (w(Y)-P(Z))/Δ, clipped at
    zero to signal that this implementation has no positive witness.
    """
    _integer(b, 0, 4096)
    _integer(q, 1, 4096)
    if not math.isfinite(normalized_gap) or normalized_gap < 0 or not 0 <= tolerance < 1:
        raise ValueError("Invalid geometric gap or relative error threshold.")
    alpha, beta = math.log1p(3*tolerance)/math.log(2), b/(b+q)
    theta = 1-alpha-beta
    applicable = theta > 1e-12
    h = -sum(t*math.log2(t) for t in (theta, alpha, beta) if t > 0) if applicable else None
    margin = theta*normalized_gap-h if applicable else None
    excluded = applicable and margin > 1e-10
    return dict(applicable=applicable, excluded=excluded, alpha=alpha, beta=beta,
                theta=theta, entropy=h, margin=margin,
                reason=("No positive theta." if not applicable else
                        "Two-error inequality violated." if excluded else "Inconclusive."))


def retrieval_test(bits, m, v, tolerance, *, b=None, q=None):
    """Reject low-width scores for Y[i,j,k,l]=[i=k][j=l], if justified.

    X is a rank-m ij|kl score plus a rank-v il|jk score. Test relative
    Frobenius error over all entries. Supply both b and q for fixed point.
    Exact recovery makes X=Y-G integral, so effective_b is zero in that case.
    """
    if not 0 <= tolerance < 1 or (b is None) != (q is None):
        raise ValueError("Supply an error threshold in [0,1) and both grid parameters or neither.")
    data = dict(bits=bits, m=m, v=v, tolerance=tolerance, b=b, q=q, **rectangle(bits, m, v))
    gap = data["normalized_gap"]
    if b is not None:
        _integer(b, 0, 4096)  # validate the supplied grid even in the exact case
        data["effective_b"] = 0 if tolerance == 0 else b
        data.update(two_error(gap, tolerance, data["effective_b"], q))
    else:
        # Thm 8.3 implies cosine² ≤ 2^-gap. Orthogonal projection then
        # lower bounds relative error against any multiple of the candidate.
        # A near-zero price difference suffers subtractive cancellation.
        # Compare before the square root can magnify floating-point noise.
        required = -math.log1p(-tolerance*tolerance)/math.log(2)
        floor = math.sqrt(-math.expm1(-math.log(2)*gap)) if gap > 1e-10 else 0.
        excluded = gap > required + 1e-10 and floor > tolerance + 1e-10
        data.update(applicable=True, excluded=excluded, real_floor=floor,
                    rank_floor=restricted_rank(bits,m,v),
                    reason="Correlation floor exceeds tolerance." if excluded else "Inconclusive.")
    return data
