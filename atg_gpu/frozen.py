"""Repeated inference with immutable, consecutive, bias-free linear maps."""
from __future__ import annotations

from dataclasses import dataclass
import math
from statistics import median
import time
import torch

try:
    from . import optimizer as opt
except ImportError:
    import optimizer as opt


def _forward(x, factors):
    for w in factors:
        x = x @ w
    return x


def _partitions(widths, rows, itemsize, limit):
    # Each boundary is either materialized offline or kept for runtime.
    n = len(widths)-1
    for mask in range(1 << (n-1)):
        cuts = [0] + [i for i in range(1, n) if mask & (1 << (i-1))] + [n]
        spans = tuple(zip(cuts, cuts[1:]))
        elements = sum(widths[i]*widths[j] for i, j in spans)
        if elements*itemsize > limit:
            continue
        groups = tuple(j-i for i, j in spans)
        yield groups, rows*elements, elements*itemsize


def _snapshot(weights, groups):
    start = 0
    factors = []
    for size in groups:
        part = weights[start:start+size]
        if size == 1:
            product = part[0].detach().clone(memory_format=torch.contiguous_format)
        else:
            # The offline cost is paid once. Round the result once per group.
            product = torch.linalg.multi_dot([w.double() for w in part]).to(weights[0].dtype)
        factors.append(product)
        start += size
    return tuple(factors)


@dataclass(frozen=True)
class FrozenChain:
    groups: tuple
    cache_bytes: int
    setup_ms: float
    trials: dict
    signature: tuple
    _factors: tuple

    @torch.no_grad()
    def __call__(self, x):
        if opt._signature((x,)) != self.signature or torch.is_autocast_enabled(x.device.type):
            raise ValueError("Input layout, device, dtype or precision changed. Freeze again.")
        return _forward(x, self._factors)


@torch.no_grad()
def freeze(x_example, *weights, max_cache_mib=256, tolerance=None, budget=4,
           rounds=5, repeats=8, seed=42):
    """Tune precomputed weight products for x @ W1 @ ... @ Wn, 1 <= n <= 7.

    This conventional optimization is independent of the geometric score.
    Groups count original weights per stored matrix. The returned object owns
    snapshots. Call freeze again to use updated weights. No activations or bias.
    """
    start = time.perf_counter()
    xs = (x_example, *weights)
    if not 2 <= len(xs) <= 8 or not all(isinstance(x, torch.Tensor) and x.ndim == 2
                                        and x.numel() > 0 for x in xs):
        raise ValueError("Expected one nonempty 2D input and 1 to 7 nonempty 2D weights.")
    if not math.isfinite(max_cache_mib) or max_cache_mib < 0:
        raise ValueError("The cache limit must be finite and nonnegative.")
    if type(budget) is not int or budget < 1:
        raise ValueError("budget must be a positive integer")
    opt.validate(xs)
    tol = opt.DEFAULT_TOLERANCE[x_example.dtype] if tolerance is None else tolerance
    if not math.isfinite(tol) or tol < 0:
        raise ValueError("tolerance must be finite and nonnegative.")
    widths = [x_example.shape[1], *(w.shape[1] for w in weights)]
    choices = sorted(_partitions(widths, x_example.shape[0], x_example.element_size(),
                                 max_cache_mib*2**20), key=lambda p: (p[1], len(p[0])))
    if not choices:
        raise ValueError("No partition fits max_cache_mib.")
    # Always include the separate factors as a fallback when possible.
    selected = choices[:budget]
    original = next((c for c in choices if len(c[0]) == len(weights)), None)
    if budget > 1 and original is not None and original not in selected:
        selected[-1] = original

    ref = _forward(x_example.double(), (w.double() for w in weights))
    trials, factors, calls = {}, {}, {}
    for groups, macs, size in selected:
        mats = _snapshot(weights, groups)
        rel, worst = opt.errors(_forward(x_example, mats), ref)
        trials[groups] = dict(rel_l2=rel, max_abs=worst, macs=macs, cache_bytes=size)
        if rel <= tol:
            factors[groups] = mats
            calls[groups] = lambda mats=mats: _forward(x_example, mats)
    if not calls:
        raise ArithmeticError("No partition passed the float64 reference check.")
    del ref
    timings = opt.measure(calls, x_example.device, rounds, repeats, seed)
    for g, times in timings.items():
        trials[g]["ms"] = median(times)
    fastest = min(timings, key=lambda g: median(timings[g]))
    # Avoid large, dense replacements of low-rank matrices on a timing tie.
    first = next(iter(calls))
    best = first if median(timings[fastest]) >= 0.95*median(timings[first]) else fastest
    return FrozenChain(best, trials[best]["cache_bytes"], 1000*(time.perf_counter()-start),
                       trials, opt._signature((x_example,)), factors[best])
