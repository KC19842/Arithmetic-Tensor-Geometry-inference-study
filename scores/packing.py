"""One-time CPU table conversion, verified unpacking and a warm replay cost estimate."""
import argparse
import time
from math import ceil
from analyze import read, np, Path, HERE, WIDTHS, save_csv


def pack(f):
    return f[:,:,::2] | (f[:,:,1::2] << 4)


def measure(model, out):
    out.mkdir(exist_ok=True, parents=True)
    rows = []
    for h in WIDTHS:
        f = model[f"f{h}"]
        for trial in range(-5, 31):
            start = time.perf_counter_ns()
            z = pack(f)
            elapsed = time.perf_counter_ns()-start
            if trial >= 0:
                rows.append(dict(h=h, trial=trial, pack_us=elapsed/1000, packed_bytes=z.nbytes))
        assert np.array_equal(z & 15, f[:,:,::2])
        assert np.array_equal(z >> 4, f[:,:,1::2])
    save_csv(out/"conversion.csv", rows)


def amortize(src, out):
    times = read(src/"conversion.csv")
    rows = []
    for exp in ("packing", "repeat"):
        for r in read(src/exp/"timing.csv"):
            h = r["h"]
            us = np.median([float(t["pack_us"]) for t in times if t["h"]==h])
            native, packed = float(r["full26_us"]), float(r["packed26_us"])
            rows.append(dict(experiment=exp, h=h, kind=r["kind"], n=r["n"], pack_us=us,
                             batches_to_pay_for_conversion=ceil(us/(native-packed)) if native>packed else "",
                             **{f"ratio_{k}_batches":round(native/(packed+us/k),6)
                                for k in (1,10,100,1000)}))
    save_csv(out/"amortized.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, default=HERE/"results/model.npz")
    p.add_argument("--out", type=Path, default=HERE/"rerun")
    a = p.parse_args()
    measure(dict(np.load(a.model, allow_pickle=False)), a.out)
    amortize(a.out, a.out)
