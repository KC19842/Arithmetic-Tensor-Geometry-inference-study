"""Conservative PyTorch FX rewrites for deterministic, frozen inference."""

from collections import Counter
from copy import deepcopy
import operator

import torch
from torch import fx, nn


def _bias(m):
    return m.bias.double() if m.bias is not None else 0


def _same_type(*layers):
    return (layers[0].weight.dtype in (torch.float16, torch.bfloat16, torch.float32, torch.float64)
            and len({(t.device, t.dtype) for m in layers for t in m.parameters()}) == 1)


def _with_weights(template, weight, bias):
    result = deepcopy(template)
    result.weight = nn.Parameter(weight.to(template.weight), requires_grad=False)
    result.bias = (nn.Parameter(bias.to(template.weight), requires_grad=False)
                   if isinstance(bias, torch.Tensor) else None)
    if type(result) is nn.Linear:
        result.in_features = weight.shape[1]
    return result


def _compose(first, second, base=None):
    """Compose affine maps. An optional base absorbs a low-rank additive branch."""
    m, k, n = first.in_features, first.out_features, second.out_features
    if k != second.in_features or not _same_type(first, second):
        return None
    if base is None:
        if m*n > m*k + k*n:  # Keep inexpensive low-rank factors separate.
            return None
    elif (base.in_features, base.out_features) != (m, n) or not _same_type(first, base):
        return None
    # Bound offline work and double-precision scratch for large projections.
    if m*n + m*k + k*n > 2**24 or m*k*n > 2**32:
        return None
    weight = second.weight.double() @ first.weight.double()
    bias = _bias(second)
    if first.bias is not None:
        bias = bias + second.weight.double() @ first.bias.double()
    if base is not None:
        weight += base.weight.double()
        bias = bias + _bias(base)
    return _with_weights(second, weight, bias)


def _sum_branches(a, b):
    if type(a) is not type(b) or not _same_type(a, b):
        return None
    if max(a.weight.numel(), b.weight.numel()) > 2**24:
        return None
    if type(a) is nn.Linear:
        if a.weight.shape != b.weight.shape:
            return None
        weight = a.weight.double() + b.weight.double()
    else:
        if any(getattr(a, key) != getattr(b, key)
               for key in ("in_channels", "out_channels", "stride", "groups", "dilation")):
            return None
        if a.kernel_size == (1, 1):
            a, b = b, a
        if (a.kernel_size != (3, 3) or a.padding != (1, 1)
                or b.kernel_size != (1, 1) or b.padding != (0, 0)
                or a.padding_mode != "zeros" or b.padding_mode != "zeros"
                or a.dilation != (1, 1)):
            return None
        # The 1x1 branch reads the center pixel of the 3x3 receptive field.
        weight = a.weight.to(torch.float64, copy=True)
        weight[:, :, 1:2, 1:2] += b.weight.double()
    return _with_weights(a, weight, _bias(a) + _bias(b))


def _check_model(model):
    if not isinstance(model, nn.Module):
        raise TypeError("Expected a torch.nn.Module.")
    for m in model.modules():
        if m.training:
            raise ValueError("Call model.eval() before fusion.")
        if m._forward_hooks or m._forward_pre_hooks or m._backward_hooks or m._backward_pre_hooks:
            raise ValueError("Remove module hooks before fusion.")
        if getattr(m, "inplace", False) or "forward" in vars(m):
            raise ValueError("In-place modules and patched forward methods are unsupported.")


@torch.no_grad()
def fuse_model(model):
    """Return (independent eval GraphModule, list of rewrite descriptions).

    The model must be pure, deterministic, stateless during forward and FX-traceable.
    FX traces Python once, so custom control flow and side effects are out of scope.
    Use inference_mode for calls and validate the result on representative inputs.
    """
    _check_model(model)
    gm = fx.symbolic_trace(deepcopy(model))
    calls = Counter(n.target for n in gm.graph.nodes if n.op == "call_module")
    changes = []

    def layer(n, consumer=None):
        # Require an ordinary unary call to a unique module. An intermediate
        # that is also read by another operation cannot be removed.
        if (not isinstance(n, fx.Node) or n.op != "call_module" or calls[n.target] != 1
                or len(n.args) != 1 or n.kwargs or not isinstance(n.args[0], fx.Node)
                or (consumer is not None and set(n.users) != {consumer})):
            return None
        return gm.get_submodule(n.target)

    def replace(root, dependencies, x, merged, label):
        if merged is None or not all(torch.isfinite(p).all().item() for p in merged.parameters()):
            return
        name = f"_folded_{len(changes)}"
        while hasattr(gm, name):
            name += "_"
        gm.add_module(name, merged)
        calls[name] = 1
        with gm.graph.inserting_before(root):
            new = gm.graph.call_module(name, (x,))
        root.replace_all_uses_with(new)
        changes.append(f"{label} at {root.name}")
        for old in (root, *dependencies):
            gm.graph.erase_node(old)

    for n in list(gm.graph.nodes):
        if n.op in ("call_method", "call_function"):
            name = n.target if isinstance(n.target, str) else getattr(n.target, "__name__", "")
            if ((name.endswith("_") and not name.endswith("__"))
                    or n.kwargs.get("inplace") or n.kwargs.get("out") is not None):
                raise ValueError("Use a model without in-place operations.")
        current = layer(n)
        if type(current) in (nn.Linear, nn.BatchNorm2d):
            prev = n.args[0]
            first = layer(prev, n)
            if type(current) is nn.BatchNorm2d and type(first) is nn.Conv2d:
                if (current.track_running_stats and current.running_mean is not None
                        and current.running_var is not None and first.out_channels == current.num_features):
                    fused = nn.utils.fuse_conv_bn_eval(first, current)
                    replace(n, (prev,), prev.args[0], fused, "Conv2d + BatchNorm2d")
            elif type(current) is nn.Linear and type(first) is nn.Linear:
                replace(n, (prev,), prev.args[0], _compose(first, current), "Sequential Linear")
        if (n.op != "call_function" or n.target not in (operator.add, torch.add)
                or n.kwargs or len(n.args) != 2):
            continue
        left, right = n.args
        a, b = layer(left, n), layer(right, n)
        if left is right or type(a) not in (nn.Conv2d, nn.Linear) or type(a) is not type(b):
            continue
        if left.args[0] is right.args[0]:
            replace(n, (left, right), left.args[0], _sum_branches(a, b), f"Parallel {type(a).__name__}")
        elif type(a) is nn.Linear:
            for base, up in ((left, right), (right, left)):
                down = up.args[0]
                if type(layer(down, up)) is nn.Linear and down.args[0] is base.args[0]:
                    merged = _compose(layer(down), layer(up), layer(base))
                    replace(n, (base, up, down), down.args[0], merged, "Linear + adapter")
                    break
    gm.delete_all_unused_submodules()
    gm.graph.lint()
    gm.recompile()
    return gm.eval().requires_grad_(False), changes
