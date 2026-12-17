"""Geometry-guided search for inference-time matrix chains. No change of dtype."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
import random
from statistics import median
import time

import torch


@dataclass(frozen=True)
class Plan:
    expr: str
    steps: tuple[tuple[int, int], ...]
    macs: int
    temp_elements: int
    wire_cost: float

    def run(self, *inputs):
        """Low-overhead path for already validated tensors."""
        values = list(inputs)
        for a, b in self.steps:
            values.append(values[a] @ values[b])
            # Both operands have a single consumer.
            values[a] = values[b] = None
        return values[-1]


@lru_cache(None)
def _trees(i, j):
    if j == i + 1:
        return (i,)
    return tuple((a, b) for k in range(i + 1, j)
                 for a in _trees(i, k) for b in _trees(k, j))


def plans(dims, batch=1):
    """Enumerate every parenthesization, scheduling the left subtree first.

    A temporary with s elements lives between two step numbers p and c.
    The ATG-inspired *proxy* is (c-p) log2(s). This is neither a GPU
    bandwidth model nor a lower bound on the time required to evaluate a plan.
    """
    dims = tuple(dims)
    n = len(dims) - 1
    if not 2 <= n <= 8 or any(type(d) is not int or d < 1 for d in dims + (batch,)):
        raise ValueError("Expected positive dimensions for 2 to 8 matrices.")

    def build(tree):
        steps = []
        macs = temp = wire = 0

        def visit(node):
            nonlocal macs, temp, wire
            if isinstance(node, int):
                return node, dims[node], dims[node+1], chr(65 + node)
            a, m, k, left = visit(node[0])
            b, _, r, right = visit(node[1])
            current = n + len(steps)
            for producer, size in ((a, batch*m*k), (b, batch*k*r)):
                if producer >= n:
                    temp += size
                    wire += (current - producer) * math.log2(size)
            steps.append((a, b))
            macs += batch*m*k*r
            return current, m, r, f"({left}{right})"

        expr = visit(tree)[3]
        return Plan(expr, tuple(steps), macs, temp, wire)

    return [build(t) for t in _trees(0, n)]


def shortlist(options, budget, geometry):
    """Always retain the minimum-MAC plan. Geometry replaces additional slots."""
    if type(budget) is not int or budget < 1:
        raise ValueError("budget must be a positive integer")
    ordered = sorted(options, key=lambda p: (p.macs, p.temp_elements, p.expr))
    if not ordered:
        raise ValueError("No plan fits the intermediate memory limit.")
    if not geometry:
        return ordered[:budget]
    # Explore alternatives that are close in arithmetic cost first.
    near = [p for p in ordered if 10*p.macs <= 11*ordered[0].macs]
    near.sort(key=lambda p: (p.wire_cost, p.macs, p.temp_elements))
    return list(dict.fromkeys([ordered[0], *near, *ordered]))[:budget]


def geometry_pick(options):
    """Static ranker, using the same 10% MAC window as shortlist."""
    lower = min(p.macs for p in options)
    return min((p for p in options if 10*p.macs <= 11*lower),
               key=lambda p: (p.wire_cost, p.macs, p.temp_elements))


DEFAULT_TOLERANCE = {torch.float16: 0.005, torch.bfloat16: 0.04,
                     torch.float32: 1e-4, torch.float64: 1e-10}


def _signature(xs):
    return tuple((x.shape, x.stride(), x.dtype, x.device) for x in xs)


def validate(xs):
    if not 2 <= len(xs) <= 8 or not all(isinstance(x, torch.Tensor) for x in xs):
        raise ValueError("Pass 2 to 8 torch.Tensor inputs.")
    x = xs[0]
    if x.ndim not in (2, 3) or x.dtype not in DEFAULT_TOLERANCE:
        raise ValueError("Expected 2D or 3D tensors in a real floating dtype.")
    if x.device.type not in ("cpu", "cuda"):
        raise ValueError("Only CPU and CUDA tensors are supported.")
    if any(t.layout != torch.strided or t.shape[:-2] != x.shape[:-2]
           or t.ndim != x.ndim or t.device != x.device or t.dtype != x.dtype for t in xs):
        raise ValueError("Use dense matrices with equal batch, dtype and device.")
    if any(a.shape[-1] != b.shape[-2] for a, b in zip(xs, xs[1:])):
        raise ValueError("Adjacent matrix dimensions must agree.")
    if torch.is_autocast_enabled(x.device.type):
        raise ValueError("Disable autocast and specify input dtypes explicitly.")


def prepare(xs, max_temp_mib):
    validate(xs)
    if not math.isfinite(max_temp_mib) or max_temp_mib < 0:
        raise ValueError("max_temp_mib must be finite and nonnegative.")
    x = xs[0]
    dims = [x.shape[-2], *(t.shape[-1] for t in xs)]
    batch = 1 if x.ndim == 2 else x.shape[0]
    options = [p for p in plans(dims, batch)
               if p.temp_elements*x.element_size() <= max_temp_mib*2**20]
    if not options:
        raise ValueError("No plan fits max_temp_mib. Increase the limit or reduce the inputs.")
    return options


def errors(result, reference):
    """Relative Frobenius error and maximum absolute error over the full tensor."""
    delta = result.double() - reference
    scale = torch.linalg.vector_norm(reference).item()
    norm = torch.linalg.vector_norm(delta).item()
    worst = delta.abs().amax().item()
    if not all(math.isfinite(v) for v in (norm, scale, worst)):
        return math.inf, math.inf
    return (norm / scale if scale else norm), worst


def measure(functions, device, rounds=5, repeats=10, seed=42):
    """Warm up, interleave in seeded random order and return per-call ms samples."""
    if rounds < 1 or repeats < 1:
        raise ValueError("Positive rounds and repeats required.")
    samples = {key: [] for key in functions}
    order = list(functions)
    rng = random.Random(seed)
    cuda = device.type == "cuda"
    if cuda:
        stream = torch.cuda.current_stream(device)
        start, end = (torch.cuda.Event(enable_timing=True) for _ in range(2))
        start.record(stream)
        end.record(stream)
    for f in functions.values():
        for _ in range(4):
            f()
    if cuda:
        stream.synchronize()
    for _ in range(rounds):
        rng.shuffle(order)
        for key in order:
            f = functions[key]
            if cuda:
                start.record(stream)
            else:
                t0 = time.perf_counter()
            for _ in range(repeats):
                f()
            if cuda:
                end.record(stream)
                end.synchronize()
                elapsed = start.elapsed_time(end)
            else:
                elapsed = 1000*(time.perf_counter() - t0)
            samples[key].append(elapsed / repeats)
    return samples


def choose(candidates, trials):
    """Stay with the first valid (usually minimum-MAC) order on close calls."""
    valid = [p for p in candidates if "ms" in trials[p.expr]]
    if not valid:
        raise ArithmeticError("No candidate met the numerical tolerance.")
    fastest = min(valid, key=lambda p: trials[p.expr]["ms"])
    base, best = trials[valid[0].expr], trials[fastest.expr]
    if best["ms"] >= 0.95*base["ms"]:
        return valid[0]
    if sum(a < b for a,b in zip(best["samples"], base["samples"])) < 0.7*len(best["samples"]):
        return valid[0]
    return fastest


@dataclass(frozen=True)
class CompiledChain:
    plan: Plan
    signature: tuple
    setup_ms: float
    trials: dict
    tolerance: float

    @torch.no_grad()
    def __call__(self, *xs):
        if _signature(xs) != self.signature:
            raise ValueError("Shape, stride, dtype or device changed. Optimize again.")
        if torch.is_autocast_enabled(xs[0].device.type):
            raise ValueError("Disable autocast to reuse this plan.")
        return self.plan.run(*xs)


@torch.no_grad()
def optimize(*tensors, budget=3, tolerance=None, max_temp_mib=256, geometry=True,
             rounds=7, repeats=16, seed=42):
    """Tune once on representative values. Reuse the result with new values.

    The accuracy check covers the tuning inputs. No gradients are recorded.
    max_temp_mib limits the sum of intermediate output sizes per plan, not
    total device memory, library workspaces or the float64 verification pass.
    """
    t0 = time.perf_counter()
    options = prepare(tensors, max_temp_mib)
    candidates = shortlist(options, budget, geometry)
    x = tensors[0]
    tolerance = DEFAULT_TOLERANCE[x.dtype] if tolerance is None else tolerance
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("tolerance must be finite and nonnegative.")
    reference = candidates[0].run(*(t.double() for t in tensors))
    trials, valid = {}, {}
    for p in candidates:
        rel, worst = errors(p.run(*tensors), reference)
        trials[p.expr] = dict(rel_l2=rel, max_abs=worst)
        if rel <= tolerance:
            valid[p] = lambda plan=p: plan.run(*tensors)
    del reference
    if not valid:
        raise ArithmeticError("Every candidate failed validation against the float64 reference.")
    timings = measure(valid, x.device, rounds, repeats, seed)
    for p, times in timings.items():
        trials[p.expr].update(ms=median(times), samples=times)
    winner = choose(candidates, trials)
    return CompiledChain(winner, _signature(tensors), 1000*(time.perf_counter()-t0),
                         trials, tolerance)
