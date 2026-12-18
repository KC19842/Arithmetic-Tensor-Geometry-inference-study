"""Check the principal numerical exclusions with integer ratios alone.

No imports from the study, no logarithms, no floating-point operations.
"""
from fractions import Fraction as F

q=26
Q=1<<q
v=F(1,Q**2-1)
adjusted=F(1,Q**2-2)
assert adjusted==v/(1-v)
assert adjusted<F(2,Q)**2


def envelope_cap(b):
    # For all c>0, max x log2(c/x) <= c/(e ln 2) < 9c/16.
    c=F(1<<(2*b-q),Q*Q-2)
    if c<=3:
        return F(9,16)*c
    # The maximum for c>3 is log2(c) at x=1. Split off the
    # integer part and bound -log2(1-2/Q^2) by 8/Q^2.
    assert 2*b-3*q>=2
    return 2*b-3*q+F(8,Q**2)


def verify():
    rows=[]
    for m,b in ((11,38),(12,40),(13,40),(14,41),(15,42),(16,42),(17,43)):
        rho=F(15,16)**m
        lhs=q*(1-2*rho/(1-v))
        rhs=envelope_cap(b)+F(4,Q)
        assert lhs>rhs and lhs>0
        # Simpler square argument with no inverse. Its coefficient uses
        # q/2, and the target must have rank below half.
        square={11:31,12:32,13:33,14:33,15:34,16:34,17:34}[m]
        c=F(1<<(2*square-q//2),Q*Q-1)
        upper=F(9,16)*c if c<=3 else 2*square-5*q//2+F(4,Q*Q)
        assert q*(1-2*rho)>2*upper
        # At b<q the original theorem already excludes this rank.
        # sqrt(v/(1-v)) < 2/Q, hence log2(1+sqrt(...)) < 4/Q.
        assert (1-v)*(q-F(4,Q)) > rho*(2*q-1)
        rows.append(dict(labels=m,excluded_through=b,square_excluded_through=square,
                    left_num=lhs.numerator,left_den=lhs.denominator,
                    right_num=rhs.numerator,right_den=rhs.denominator))
    return rows


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    for r in verify():
        print(r["labels"],r["excluded_through"]+1)
