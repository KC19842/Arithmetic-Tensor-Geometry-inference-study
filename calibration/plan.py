"""Rule out packed widths for the fixed-point two-bank contract in THEORY.md.

Only the square correction bound is used. Apply to the output of your
existing filters. A retained width still needs a feasibility check.
"""
import argparse
import json
from fractions import Fraction

from bounds import Proposal, margin, GUARD
from certificates import witness


def plan(n, b, q, epsilon, widths):
    """All positive splits of each supplied K use one (n,b,q,epsilon) contract."""
    values = list(widths)
    if not values or any(type(k) is not int or not 2<=k<=1<<257 for k in values):
        raise ValueError('Supply integer total widths K from 2 through 2^257')
    options = sorted(set(values))

    def balanced(k):
        half = (k+1)//2
        return Proposal(n,half,half,b,q,epsilon)

    # Floating point suggests one split. Only a one-sided integer proof
    # permits a skip. Failure to enclose a positive gap retains all widths.
    lo,hi = 0,len(options)
    while lo<hi:
        mid=(lo+hi)//2
        if margin(balanced(options[mid]))>GUARD:
            lo=mid+1
        else:
            hi=mid
    candidate = options[lo-1] if lo else 0
    proof = witness(balanced(candidate)) if candidate else None
    cutoff = candidate if proof else 0
    return dict(n=n,b=b,q=q,epsilon=str(epsilon),
                excluded=[k for k in options if k<=cutoff],
                unresolved=[k for k in options if k>cutoff],
                certified_through=cutoff,balanced_width_per_bank=(cutoff+1)//2,
                certificate=proof)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--n',type=int,required=True,help='d = 2^n labels')
    cli.add_argument('--b',type=int,required=True,help='output grid spacing 2^-b')
    cli.add_argument('--q',type=int,required=True,help='correction modulus 2^q, q >= 1')
    cli.add_argument('--epsilon',type=Fraction,required=True,help='relative Frobenius error, e.g. 1/1024')
    cli.add_argument('widths',nargs='+',type=int,help='candidate total widths K=m+v')
    args = cli.parse_args()
    print(json.dumps(plan(**vars(args)),indent=2))
