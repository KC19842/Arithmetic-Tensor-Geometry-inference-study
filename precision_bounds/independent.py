"""Outward 400-bit log calculations for the two analytic rank tests.

Self-contained standard-library verification. The b values can have 87
decimal digits, so evaluate both endpoints before rounding to integers.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

B=1<<400
M=1<<26
v=F(1,M*M-1)


def natural(x):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    n=137 if x==2 else 10
    assert t**(2*n+1)*B<1
    lower=2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
    upper=lower+2*t**(2*n+1)/((2*n+1)*(1-t*t))
    return F((lower*B).__floor__(),B),F((upper*B).__ceil__(),B)


@lru_cache(None)
def coefficient(tangent=False):
    x=v if tangent else v/(1-v)
    factor=1 if tangent else (1-v)
    d=isqrt(B*B*x.numerator//x.denominator)
    assert F(d,B)**2<=x<F(d+1,B)**2
    c,e=natural(F(2))
    lower=natural(1+F(d,B))[0]/e
    upper=natural(1+F(d+1,B))[1]/c
    if tangent:
        # For epsilon <= 2/M, 2*epsilon*ln(M/(1+epsilon)) < 1-epsilon.
        assert F(4,M)*26 < 1-F(2,M)
    return factor*(26-upper),factor*(26-lower)


def certified(j,tangent=False):
    a,b=coefficient(tangent)
    ratio=F(16**j,15**j)
    lo=(a*ratio-26).__ceil__()
    hi=(b*ratio-26).__ceil__()
    if lo!=hi:
        raise ArithmeticError("Insufficient precision to resolve the integer")
    return lo
