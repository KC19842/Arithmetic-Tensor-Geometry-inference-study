"""CPU selection of a layout for symmetric V6 tables. No model or GPU dependencies."""
from functools import lru_cache
import numpy as np

LAG = 37
BUDGET = 256
SEED = 7591
RULES = ("prefix", "midpoint", "stratified", "uniform", "full")


def sample(n, method="stratified", seed=SEED):
    """Build an index pair once per batch length. The starts are distinct."""
    span = n-LAG
    if span < BUDGET:
        raise ValueError("Not enough rows for 256 lag pairs")
    if method == "uniform":
        left = np.random.default_rng(seed).choice(span, BUDGET, replace=False)
    elif method in ("stratified", "midpoint"):
        edges = np.arange(BUDGET+1, dtype=np.int64)*span//BUDGET
        if method == "midpoint":
            left = (edges[:-1]+edges[1:])//2
        else:
            left = np.random.default_rng(seed).integers(edges[:-1], edges[1:])
    else:
        raise ValueError(method)
    left = left.astype(np.intp, copy=False)
    right = left+LAG
    left.flags.writeable = right.flags.writeable = False
    return left, right


@lru_cache(maxsize=64)
def cached(n, method, seed):
    return sample(n, method, seed)


def matches(x, method="stratified", seed=SEED):
    """Return numerator and denominator of the lag-37 estimate, or of the population."""
    if x.ndim != 2 or x.shape[1] != 4 or x.dtype != np.int32:
        raise ValueError("Expected an n by 4 int32 query matrix")
    n = len(x)
    if n < LAG + BUDGET or method not in RULES:
        raise ValueError("Invalid size or rule")
    if method in ("prefix", "full"):
        length = BUDGET if method == "prefix" else n-LAG
        left, right = slice(0, length), slice(LAG, LAG+length)
    else:
        length = BUDGET
        left, right = cached(n, method, seed)
    if x.strides[-1] == 4:
        # Equality of the first two int32 codes equals equality of their 64 raw bits.
        key = x.view(np.int64)[:, 0]
        count = np.count_nonzero(key[left] == key[right])
    else:
        count = np.count_nonzero((x[left, 0] == x[right, 0]) & (x[left, 1] == x[right, 1]))
    return int(count), length


def choose(x, method="stratified", seed=SEED):
    """Tables must already be validated as symmetric. Return a layout, never a score."""
    if method not in RULES:
        raise ValueError(method)
    if len(x) < LAG + BUDGET:
        return "packed"
    value, size = matches(x, method, seed)
    return "packed" if value*16 >= size else "triangular"
