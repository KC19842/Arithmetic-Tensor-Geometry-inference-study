"""CUDA Graph replay for the signed score. Run fit.py first or reuse results/model.npz."""
import argparse
import hashlib
import json
import platform
import time
import torch
from cuda_bridge import Kernels
from task import (HERE, SEEDS, WIDTHS, inputs, np, Path, save_csv, score)

TRIALS = 21
WARM = 5
UNROLL = 64
KINDS = ("pairs", "repeat256", "uniform")
SIZES = (4096, 65536, 262144)
MODES = (("full26", 26, False), ("full2", 2, False),
         ("full1", 1, False), ("parity1", 1, True))


def digest(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def batch(kernels, model, seed, h, n, kind, rng, stream, packing, repeat):
    x = inputs(model, h, seed, kind, n)
    f = model[f"f{h}"]
    if not (0 <= x.min() <= x.max() < 1 << (3*h) and 1 <= f.min() <= f.max() <= 15):
        raise ValueError("Invalid input")
    reference = score(x, f, h)
    xgpu = torch.from_numpy(x).cuda()
    if repeat:
        compact = torch.from_numpy(f[:,:,::2] | (f[:,:,1::2] << 4)).cuda()
    fgpu = torch.from_numpy(f).cuda()
    y = torch.empty(n, dtype=torch.int32, device="cuda")
    graphs = {}
    checks = []
    events = [torch.cuda.Event(enable_timing=True) for _ in range(2)]
    if packing and not repeat:
        compact = torch.from_numpy(f[:,:,::2] | (f[:,:,1::2] << 4)).cuda()
    options = (MODES[0], ("packed26", 26, False)) if packing else MODES
    if repeat:
        options = options[::-1]
    for name, q, simplify in options:
        packed = name == "packed26"
        table = compact if packed else fgpu
        for _ in range(3):
            kernels.score(xgpu, table, y, h, q, simplify, packed)
        g = torch.cuda.CUDAGraph()
        g.capture_begin()
        for _ in range(UNROLL):
            kernels.score(xgpu, table, y, h, q, simplify, packed)
        g.capture_end()
        y.fill_(-1)
        g.replay()
        actual = y.cpu().numpy()
        expected = (reference % (1 << q)).astype(np.int32)
        if not np.array_equal(actual, expected):
            raise RuntimeError((name, "wrong score"))
        checks.append(dict(seed=seed, h=h, n=n, kind=kind, mode=name,
                           input_sha=digest(x), output_sha=digest(actual)))
        graphs[name] = g
    rows = []
    for trial in range(-WARM, TRIALS):
        for pos, name in enumerate(rng.permutation(list(graphs))):
            events[0].record(stream)
            graphs[name].replay()
            events[1].record(stream)
            events[1].synchronize()
            elapsed = events[0].elapsed_time(events[1])
            if trial >= 0:
                rows.append(dict(seed=seed, h=h, n=n, kind=kind, trial=trial, pos=pos,
                                 mode=name, us=f"{elapsed*1000/UNROLL:.9f}"))
    for g in graphs.values():
        g.reset()
    return rows, checks


def run(file, out, packing, repeat):
    out.mkdir(exist_ok=True, parents=True)
    model = dict(np.load(file, allow_pickle=False))
    torch.empty(1, device="cuda")
    start = time.perf_counter()
    kernels = Kernels()
    compile_ms = (time.perf_counter()-start)*1000
    order = 7631 if repeat else 2157
    rng = np.random.default_rng(order)
    cases = [(seed,h,n,kind) for seed in ((671,782) if repeat else SEEDS)
             for h in WIDTHS for n in SIZES for kind in KINDS]
    rng.shuffle(cases)
    rows, checks = [], []
    stream = torch.cuda.Stream()
    try:
        with torch.cuda.stream(stream):
            for i, args in enumerate(cases):
                r,c = batch(kernels, model, *args, rng, stream, packing, repeat)
                rows.extend(r)
                checks.extend(c)
                if (i+1)%9 == 0:
                    print(i+1, "of", len(cases), flush=True)
    finally:
        kernels.close()
    save_csv(out / "gpu.csv", rows)
    save_csv(out / "checks.csv", checks)
    meta = dict(device=torch.cuda.get_device_name(), system=platform.system(),
                python=platform.python_version(), numpy=np.__version__, torch=str(torch.__version__),
                cuda=torch.version.cuda, compile_and_load_ms=round(compile_ms, 3),
                warmups=WARM, trials=TRIALS, unroll=UNROLL, order_seed=order,
                model_sha256=hashlib.sha256(file.read_bytes()).hexdigest())
    (out/"run.json").write_text(json.dumps(meta, indent=2)+"\n", encoding="utf8", newline="\n")
    print(meta)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, default=HERE/"results/model.npz")
    p.add_argument("--out", type=Path, default=HERE/"rerun")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--packing", action="store_true", help="Run the separate 26-bit pair in out/packing")
    group.add_argument("--repeat", action="store_true", help="Replicate with new seeds and reversed setup")
    a = p.parse_args()
    target = a.out/"repeat" if a.repeat else a.out/"packing" if a.packing else a.out
    run(a.model, target, a.packing or a.repeat, a.repeat)
