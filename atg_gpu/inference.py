"""Select a repeatable inference path for a deterministic, single-tensor model."""
from __future__ import annotations

import copy
import math
from statistics import median
import threading
import time

import torch

if __package__:
    from . import optimizer
    from .fusion import fuse_model
else:
    import optimizer
    from fusion import fuse_model


def _signature(x):
    return (x.shape, x.stride(), x.device, x.dtype, x.layout)


def _precision():
    return torch.get_float32_matmul_precision(), torch.backends.cudnn.conv.fp32_precision


class _Replay:
    """Private replay state. A single owner stream serializes all work."""

    def __init__(self, model, example):
        self.model = model
        self.input = example.detach().clone(memory_format=torch.preserve_format)
        self.graph = torch.cuda.CUDAGraph()
        with torch.cuda.device(example.device):
            current = torch.cuda.current_stream()
            capture = torch.cuda.Stream(device=example.device)
            capture.wait_stream(current)
            with torch.cuda.stream(capture):
                for _ in range(4):
                    model(self.input)
            capture.synchronize()
            with torch.cuda.graph(self.graph, stream=capture):
                self.output = model(self.input)

    def __call__(self, x):
        self.input.copy_(x)
        self.graph.replay()
        # A caller can retain the result indefinitely without a later replay
        # overwriting it. Benchmark this copy as part of the graph's cost.
        return self.output.clone()


class Predictor:
    """Fixed-layout inference callable. Owns one frozen path and its buffers."""

    def __init__(self, run, sample, method, changes, trials, rejected, setup_ms):
        self._run = run
        self._sig = _signature(sample)
        self._precision = _precision()
        self._thread = threading.get_ident()
        self._stream = (torch.cuda.current_stream(sample.device).cuda_stream
                        if isinstance(run, _Replay) else None)
        self.method, self.changes = method, tuple(changes)
        self.trials, self.rejected = trials, rejected
        self.setup_ms = setup_ms

    @torch.no_grad()
    def __call__(self, x):
        if not isinstance(x, torch.Tensor) or _signature(x) != self._sig:
            raise ValueError("Input shape, strides, device and dtype must match calibration.")
        if torch.is_autocast_enabled(x.device.type) or _precision() != self._precision:
            raise ValueError("Restore the calibration precision settings or prepare again.")
        if self._stream is not None and (threading.get_ident() != self._thread or
                torch.cuda.current_stream(x.device).cuda_stream != self._stream):
            raise RuntimeError("Use a separate predictor per CUDA stream and thread.")
        return self._run(x)


def _check_input(model, samples, tolerance):
    if not isinstance(model, torch.nn.Module) or any(m.training for m in model.modules()):
        raise ValueError("Pass a PyTorch module in evaluation mode, including all children.")
    if any(m._forward_hooks or m._forward_pre_hooks or m._backward_hooks or m._backward_pre_hooks
           for m in model.modules()):
        raise ValueError("Modules with hooks are not supported.")
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("tolerance must be finite and nonnegative.")
    for x in samples:
        if (not isinstance(x, torch.Tensor) or not x.is_floating_point() or
                x.layout != torch.strided or not x.is_contiguous() or not x.numel() or
                x.device.type not in ("cpu", "cuda") or _signature(x) != _signature(samples[0])):
            raise ValueError("Use matching nonempty contiguous float tensors on CPU or CUDA.")
    device = samples[0].device
    if any(t.device != device for t in (*model.parameters(), *model.buffers())):
        raise ValueError("Model and examples must be on the same device.")
    if torch.is_autocast_enabled(device.type):
        raise ValueError("Disable autocast for inference calibration.")


def _reference(model, x):
    probe = x.clone()
    output = model(probe)
    if not isinstance(output, torch.Tensor) or not output.is_floating_point() or not output.numel():
        raise ValueError("The model must return one nonempty floating-point tensor.")
    if output.device != x.device or not torch.isfinite(output).all().item():
        raise ArithmeticError("The original model returned invalid results.")
    if not torch.equal(x, probe):
        raise ValueError("The model modified its input.")
    return output.detach().clone()


@torch.inference_mode(False)
@torch.no_grad()
def _prepare(model, samples, *, graphs=True, tolerance=1e-4, require_argmax=False,
             rounds=7, repeats=12, seed=42):
    """Return a predictor plus calibrated paths for the comparison harness."""
    start = time.perf_counter()
    _check_input(model, samples, tolerance)
    x = samples[0]
    baseline = copy.deepcopy(model).eval().requires_grad_(False)
    refs = [_reference(baseline, sample) for sample in samples]
    if not torch.equal(refs[0], _reference(baseline, x)):
        raise ValueError("This model is not repeatable in evaluation mode.")
    if require_argmax and any(r.ndim < 2 for r in refs):
        raise ValueError("Argmax validation requires a final class dimension.")
    methods, trials, rejected = {}, {}, {}

    def validate(name, fn):
        worst = 0.0
        for sample, reference in zip(samples, refs):
            value = fn(sample)
            if (not isinstance(value, torch.Tensor) or value.shape != reference.shape or
                    value.dtype != reference.dtype or value.device != reference.device):
                rejected[name] = "Output signature changed."
                return
            rel, _ = optimizer.errors(value, reference.double())
            if rel > tolerance:
                rejected[name] = f"Relative error {rel:.4g} exceeded the tolerance."
                return
            if require_argmax and not torch.equal(value.argmax(-1), reference.argmax(-1)):
                rejected[name] = "Predicted class changed on calibration."
                return
            worst = max(worst, rel)
        methods[name] = fn
        trials[name] = dict(calibration_error=worst)

    validate("eager", baseline)
    if "eager" not in methods:
        raise ValueError("The snapshot did not reproduce its reference outputs.")
    changes = []
    try:
        fused, changes = fuse_model(baseline)
        if changes:
            validate("fused", fused)
    except (torch.fx.proxy.TraceError, TypeError, ValueError, RuntimeError, NotImplementedError) as exc:
        rejected["fused"] = str(exc)
    if graphs and x.is_cuda:
        for parent, name in (("eager", "graph"), ("fused", "combined")):
            if parent not in methods:
                continue
            try:
                validate(name, _Replay(methods[parent], x))
            except RuntimeError as exc:
                rejected[name] = str(exc)
    times = optimizer.measure({k: (lambda f=f: f(x)) for k, f in methods.items()},
                              x.device, rounds, repeats, seed)
    for name, values in times.items():
        trials[name].update(ms=median(values), samples=values)
    # Prefer the baseline on ties or inconsistent calibration measurements.
    stable = [name for name, values in times.items()
              if median(values) < 0.95*median(times["eager"])
              and sum(a < b for a, b in zip(values, times["eager"])) >= 0.7*rounds]
    winner = min(stable, key=lambda n: trials[n]["ms"], default="eager")
    predictor = Predictor(methods[winner], x, winner, changes, trials, rejected,
                          1000*(time.perf_counter()-start))
    return predictor, methods


def accelerate(model, example, *checks, graphs=True, tolerance=1e-4,
               require_argmax=False, rounds=7, repeats=12, seed=42):
    """Optimize repeated inference on a frozen copy of an eval-mode module.

    Supply one or more contiguous, identically shaped representative tensors.
    Only pure, deterministic, stateless tensor-to-tensor forwards are supported.
    No input mutation, dynamic Python control flow, hooks or side effects.
    Prepare before concurrent GPU work. Use one predictor per thread/stream.
    For classification, require_argmax checks last-axis agreement on calibration.
    """
    predictor, _ = _prepare(model, (example, *checks), graphs=graphs, tolerance=tolerance,
                            require_argmax=require_argmax, rounds=rounds, repeats=repeats,
                            seed=seed)
    return predictor
