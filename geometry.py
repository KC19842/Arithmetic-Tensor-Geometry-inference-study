"""Plane geometry for independent shared indices in ATG §1.

Distances are in the caller's abstract placement. No runtime calibration.
"""
from math import dist, fsum, isfinite, log2


def half_perimeter(points):
    """Convex-hull semiperimeter, including the segment convention."""
    points = [tuple(map(float, p)) for p in points]
    if not points or any(len(p) != 2 or not all(map(isfinite, p)) for p in points):
        raise ValueError("Supply nonempty finite planar sites.")
    points = sorted(set(points))
    if len(points) <= 2:
        return dist(points[0], points[-1])

    def side(seq):
        h = []
        for p in seq:
            while len(h) > 1:
                a, b = h[-2:]
                if (b[0]-a[0])*(p[1]-a[1]) > (b[1]-a[1])*(p[0]-a[0]):
                    break
                h.pop()
            h.append(p)
        return h[:-1]

    h = side(points) + side(reversed(points))
    return 0.5*fsum(dist(a, b) for a, b in zip(h, h[1:]+h[:1]))


def wire_cost(points, dimension):
    """ATG Δ(I) log₂ d. Two sites form a wire, more sites share a label."""
    if type(dimension) is not int or dimension < 1:
        raise ValueError("Expected a positive integer alphabet size.")
    return half_perimeter(points) * log2(dimension)


def product_cost(terms, power=1):
    """Price of a genuine power of a product of independent shared labels."""
    if type(power) is not int or power < 1:
        raise ValueError("Expected positive integer tensor multiplicity.")
    return power * fsum(wire_cost(points, dimension) for points, dimension in terms)
