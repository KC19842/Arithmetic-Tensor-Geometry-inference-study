"""Count dense inference work and logical tensor traffic in a separate pass.

See METRICS.md for the arithmetic convention and the hardware-counter probe.
"""
from collections import Counter
import math

import torch
from torch.utils._python_dispatch import TorchDispatchMode
from torch.utils._pytree import tree_leaves


_SKIP = {"view", "_unsafe_view", "t", "transpose", "permute", "alias", "detach",
         "unsqueeze", "squeeze", "slice", "select", "as_strided", "expand",
         "empty", "empty_like", "empty_strided", "new_empty", "lift_fresh"}
_COMPARE_OR_MOVE = {"relu", "relu_", "threshold", "max_pool2d", "max_pool2d_with_indices",
                    "clone", "copy_", "contiguous", "_to_copy", "cat", "stack"}


def _bytes(items):
    return sum(x.numel() * x.element_size() for x in tree_leaves(items)
               if isinstance(x, torch.Tensor))


def _work(op, args, out):
    value = out[0] if isinstance(out, (list, tuple)) else out
    if not isinstance(value, torch.Tensor):
        return None
    n = value.numel()
    if op in {"mm", "bmm", "matmul", "linear"}:
        bias = op == "linear" and len(args) > 2 and args[2] is not None
        return n * (2*args[0].shape[-1] + int(bias))
    if op in {"addmm", "baddbmm"}:
        return n * (2*args[1].shape[-1] + 1)
    if op in {"convolution", "_convolution", "conv2d", "cudnn_convolution"}:
        if op in {"convolution", "_convolution"} and args[6]:
            return None
        bias = op != "cudnn_convolution" and len(args) > 2 and args[2] is not None
        return n * (2*math.prod(args[1].shape[1:]) + int(bias))
    if op in {"native_batch_norm", "cudnn_batch_norm", "batch_norm",
              "_native_batch_norm_legit_no_training", "_native_batch_norm_legit",
              "_batch_norm_with_update", "_batch_norm_no_update", "miopen_batch_norm"}:
        return 2*n
    if op in {"add", "sub", "mul", "div", "add_", "sub_", "mul_", "div_"}:
        return n
    if op in _COMPARE_OR_MOVE:
        return 0
    return None


class _Count(TorchDispatchMode):
    def __init__(self):
        super().__init__()
        self.ops, self.ignored, self.unknown = Counter(), Counter(), Counter()
        self.read = self.write = self.flops = 0

    def __torch_dispatch__(self, func, types, args=(), kwargs=None):
        kwargs = kwargs or {}
        out = func(*args, **kwargs)
        op = func._schema.name.split("::")[-1]
        if op in _SKIP:
            self.ignored[op] += 1
            return out
        self.ops[op] += 1
        # copy_ overwrites rather than reads the old destination contents.
        self.read += _bytes((args[1:] if op == "copy_" else args, kwargs))
        self.write += _bytes(out)
        work = _work(op, args, out)
        if work is None:
            self.unknown[op] += 1
        else:
            self.flops += work
        return out


@torch.no_grad()
def profile(model, x, *, graph_io=False):
    """Trace one eager pass of the actual underlying model outside wall timings.

    Pass the graph's underlying module with graph_io=True to include static
    input copy and output clone. A CUDA graph replay cannot itself be traced.
    """
    meter = _Count()
    with meter:
        y = model(x)
    if graph_io:
        meter.read += _bytes((x, y))
        meter.write += _bytes((x, y))
        meter.ops["graph_input_copy"] += 1
        meter.ops["graph_output_clone"] += 1
    if not meter.ops:
        raise ValueError("No data operations traced. Supply the underlying eager model.")
    return dict(read_bytes=meter.read, write_bytes=meter.write, flops=meter.flops,
                operators=sum(meter.ops.values()), op_counts=dict(meter.ops),
                unknown_flop_ops=dict(meter.unknown), ignored_ops=dict(meter.ignored),
                input_bytes=_bytes(x), output_bytes=_bytes(y))


if __name__ == "__main__":
    from atg_gpu import fusion
    from modes import load
    nn = torch.nn
    x = torch.ones(2, 3)
    counts = profile(nn.Linear(3, 4).eval(), x)
    assert counts["flops"] == 56 and counts["operators"] == 1
    assert counts["read_bytes"] == 4*(6+12+4) and counts["write_bytes"] == 4*8
    cnn = nn.Conv2d(2, 4, 3, groups=2, bias=False).eval()
    assert profile(cnn, torch.ones(2, 2, 5, 5))["flops"] == 2*4*3*3*9*2
    x = torch.ones(2, 1, 28, 28)
    for name in ("conv", "mlp", "modes"):
        module = load(name, "cpu")
        a = profile(module, x)
        b = profile(module, x, graph_io=True)
        assert not a["unknown_flop_ops"], a
        assert b["operators"] == a["operators"] + 2
        assert b["read_bytes"] - a["read_bytes"] == x.numel()*4 + 2*10*4
        assert b["write_bytes"] - a["write_bytes"] == x.numel()*4 + 2*10*4
        if name == "conv":
            folded, _ = fusion.fuse_model(module)
            c = profile(folded, x)
            assert 0 < c["flops"] < a["flops"] and 0 < c["operators"] < a["operators"]
        if name == "mlp":
            assert a["flops"] == 2*(2*(784*256 + 256*128 + 128*10) + 256+128+10)
        print(name, a)
