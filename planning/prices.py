"""ATG Theorem 8.1 on auxiliary sharing tensors. Never a timing lower bound."""
from math import log2, isfinite


def modular_lower(w,delta,eps,b,q,chi=0.0):
    """Plug-in lower estimate from the two-error theorem with known upper bounds.

    Requires an actual decomposition satisfying the hypotheses. For nonzero
    errors the caller must provide valid excess-price bounds via chi.
    Return None if the theorem's positive theta condition is not available.
    Floating-point exploratory values are never used to certify pruning.
    """
    if (type(b) is not int or type(q) is not int or b<0 or q<1 or
            any(x<0 or not isfinite(x) for x in (w,delta,eps,chi))):
        raise ValueError("Nonnegative geometry, error and grid and positive modular precision required")
    alpha=log2(1+3*eps)
    beta=b/(b+q)
    theta=1-alpha-beta
    if theta<=0:
        return None
    entropy=-sum(p*log2(p) for p in (theta,alpha,beta) if p>0)
    return max(0,w-((alpha+beta)*chi+delta*entropy)/theta)


def exact_price(w,spread=1.):
    """Integer exact auxiliary labels, Y=Z, b=epsilon=0, G=0.
    All sites fit inside a width-one rectangle of height spread.
    This upper bound on delta multiplies zero entropy.
    """
    return modular_lower(w,1+spread,0,0,26)
