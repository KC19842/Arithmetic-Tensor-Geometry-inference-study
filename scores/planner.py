"""One-sided total-width exclusions for the signed learned score. See THEORY.md."""
import argparse
from functools import lru_cache
from math import isqrt, prod
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "calibration"))
from certificates import SCALE, ceil_sqrt, enclose_exp


def binary_rank(matrix):
    """GF(2) elimination. Never compute the rank of a parity matrix over R."""
    basis = {}
    packed = np.packbits(matrix & 1, axis=1, bitorder="little")
    for row in packed:
        word = int.from_bytes(row, "little")
        while word:
            pivot = word.bit_length()
            if pivot not in basis:
                basis[pivot] = word
                break
            word ^= basis[pivot]
    return len(basis)


def field_ranks(f):
    if f.dtype != np.uint8 or f.ndim != 3 or f.shape[0] != 3 or f.shape[1] != f.shape[2]:
        raise ValueError("Need three square uint8 tables")
    if not (1 <= f.min() <= f.max() <= 15):
        raise ValueError("Unexpected factor range")
    return tuple(binary_rank(a) for a in f)


@lru_cache(None)
def log_endpoints(r, depth):
    # n = log2(r), Q = 2**depth. Enclose Q*n by bit lengths.
    value = pow(r, 1 << depth)
    return value.bit_length()-1, (value-1).bit_length()


@lru_cache(None)
def square(r, capacity):
    """Enclose the lower target and upper total bank contribution after one extra channel."""
    width = (capacity+2)//2
    depth = 12
    low, high = log_endpoints(r, depth)
    z = (pow(width, 1 << (depth-1))-1).bit_length()
    bottom = isqrt(2*low*low)
    top = ceil_sqrt(2*high*high) if 2*z*z >= high*high else z+ceil_sqrt(high*high-z*z)
    lower = enclose_exp(bottom, depth)[0]
    upper = 2*enclose_exp(top, depth)[1]
    return lower, upper


def screen(r, capacity, q, budget2=0, b=0, rho=None):
    """Use the actual binary rank r, a total cap K and an absolute squared error budget.
    rho, when present, is an additional upper bound on each candidate feature rank.
    'open' never certifies feasibility. q=1 crossed is feasible for unrestricted factors.
    """
    if any(type(a) is not int for a in (r, capacity, q, budget2, b)):
        raise TypeError("Integer arguments required")
    if not (0 <= r <= 1<<60 and 0 <= capacity <= 1<<128 and 1 <= q <= 26
            and 0 <= b <= 64 and budget2 >= 0):
        raise ValueError("Invalid rank, total capacity, precision or budget")
    if rho is not None and (type(rho) is not int or rho <= 0):
        raise ValueError("Invalid feature rank cap")
    support = budget2 << (2*b)
    active = q > 1 and r > 0
    # The h=1 slice of the original corrected score already has rank r.
    rank = active and capacity + support//r < r
    feature = active and rho is not None and (1+rho*rho)*capacity < 2*r*r-1-2*support
    lower, upper = square(r, capacity) if active else (0,0)
    delta = lower - upper - support*SCALE if active else 0
    atg = delta > 0
    decision = ("crossed" if q == 1 and capacity >= 1 and rho is None else
                "rank" if rank else "feature" if feature else "square" if atg else "open")
    return dict(support=support, rank_reject=int(rank), feature_reject=int(feature),
                square_reject=int(atg), decision=decision, lower=lower,
                upper_banks=upper, scale=SCALE, margin_numerator=delta)


if __name__ == "__main__":
    import json
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, default=HERE/"results/model.npz")
    p.add_argument("--h", type=int, choices=[7,8,9], default=9)
    p.add_argument("--q", type=int, default=26)
    p.add_argument("--capacity", type=int, default=1<<29)
    p.add_argument("--budget2", type=int, default=0)
    p.add_argument("--b", type=int, default=0)
    p.add_argument("--rho", type=int)
    a = p.parse_args()
    with np.load(a.model, allow_pickle=False) as model:
        ranks = field_ranks(model[f"f{a.h}"])
    result = screen(prod(ranks), a.capacity, a.q, a.budget2, a.b, a.rho)
    print(json.dumps(dict(field_ranks=ranks, r=prod(ranks), capacity=a.capacity,
                          q=a.q, budget2=a.budget2, b=a.b, rho=a.rho, **result), indent=2))
