"""Seeded CPU timing blocks. No hardware communication is timed."""
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
from time import perf_counter_ns
import csv
import gc
import platform
import sys
import tracemalloc

import numpy as np
from protocol import build, inputs, F, G, METHODS, PLACES, PANELS

BLOCKS = 31
WARM = 4
SIZES = (8192, 65536)
INPUT_SEED = 130170
ORDER_SEED = 143171


def write(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def checksum(a,b,y):
    return sha256(a.tobytes()+b.tobytes()+y.tobytes()).hexdigest()


def design():
    rng = Random(ORDER_SEED)
    for n,place,panel in product(SIZES,PLACES,PANELS):
        for block in range(BLOCKS):
            modes = list(METHODS)
            rng.shuffle(modes)
            for i,mode in enumerate(modes):
                yield n,place,panel,block,i,mode


def fixtures():
    rows = []
    for n,place,panel in product(SIZES,PLACES,PANELS):
        a,b = inputs(panel,n,INPUT_SEED)
        y = F[a]*G[b]
        assert y.dtype == np.uint8
        state = checksum(a,b,y)
        assert len(np.unique((a.astype(int)<<4)|b)) == 256
        for mode in METHODS:
            out = build(mode,place,panel)(a,b)
            assert checksum(*out)==state
            rows.append(dict(n=n,place=place,panel=panel,method=mode,
                             check_sha256=state))
    return rows


def measure(out):
    # Only scalar host metadata. No usernames, machine names or local paths.
    write(out/"host.csv",[dict(platform=platform.system(),arch=platform.machine(),
             python=platform.python_version(),numpy=np.__version__,blocks=BLOCKS,
             warmups=WARM,input_seed=INPUT_SEED,order_seed=ORDER_SEED)])
    rows = []
    peaks = []
    last = None
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        for n,place,panel,block,i,mode in design():
            key = n,place,panel
            if key!=last:
                a,b = inputs(panel,n,INPUT_SEED)
                expected = checksum(a,b,F[a]*G[b])
                impl = {k:build(k,place,panel) for k in METHODS}
                for k,op in impl.items():
                    for _ in range(WARM):
                        op(a,b)
                    tracemalloc.start()
                    result = op(a,b)
                    _,peak = tracemalloc.get_traced_memory()
                    tracemalloc.stop()
                    assert checksum(*result)==expected
                    peaks.append(dict(n=n,place=place,panel=panel,method=k,trace_bytes=peak))
                    del result
                last = key
                print("Timing",*key,flush=True)
            t = perf_counter_ns()
            for _ in range(50):
                build(mode,place,panel)
            setup = perf_counter_ns()-t
            op = impl[mode]
            repeats = 4 if n==SIZES[0] else 2
            t = perf_counter_ns()
            for _ in range(repeats):
                result = op(a,b)
                # Release each result in the timing window.
                del result
            elapsed = perf_counter_ns()-t
            rows.append(dict(n=n,place=place,panel=panel,block=block,slot=i,
                             method=mode,setup_50_ns=setup,iterations=repeats,elapsed_ns=elapsed))
    finally:
        if was_enabled:
            gc.enable()
    write(out/"timings.csv",rows)
    write(out/"trace.csv",peaks)


def validate(source):
    meta, = read(source/"host.csv")
    assert tuple(map(int,[meta["blocks"],meta["warmups"],meta["input_seed"],meta["order_seed"]]))==(
        BLOCKS,WARM,INPUT_SEED,ORDER_SEED)
    raw = read(source/"timings.csv")
    for row,key in zip(raw,design(),strict=True):
        assert (int(row["n"]),row["place"],row["panel"],int(row["block"]),
                int(row["slot"]),row["method"])==key
        assert int(row["elapsed_ns"])>0 and int(row["setup_50_ns"])>0
        assert int(row["iterations"])==(4 if key[0]==SIZES[0] else 2)
    peaks = read(source/"trace.csv")
    for row,key in zip(peaks,product(SIZES,PLACES,PANELS,METHODS),strict=True):
        assert (int(row["n"]),row["place"],row["panel"],row["method"])==key
        assert int(row["trace_bytes"])>0
    return raw,peaks
