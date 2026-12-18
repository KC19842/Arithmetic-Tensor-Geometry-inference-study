"""Workload, seed and kernel definitions shared across the two studies."""
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"scores"))
from task import inputs, score, save_csv

# (plan, threads, queries per thread, staged rows per field)
BASE = [("byte",128,1,0), ("packed",128,1,0)]
MENU = BASE+[("g64",64,1,0), ("g256",256,1,0),
             ("two_near",128,2,0), ("two_far",128,2,0),
             ("memo_near",128,2,0), ("memo_far",128,2,0),
             ("tile8",256,4,8), ("tile32",256,4,32), ("tile64",256,4,64)]
NAMES = [p[0] for p in MENU[1:]]
REPS = 16
SELECTION = 5
TRIALS = 20


def definitions(phase):
    if phase in ("confirm_small","confirm_large"):
        n,seeds=((8192,(1531,1621)) if phase=="confirm_small" else (131072,(2027,2111)))
        return [(h,n,k,s) for h in (7,8,9) for k in
                ("pairs","uniform","repeat256","anchor","mixed","stride","prefix8","shift") for s in seeds]
    if phase == "pilot":
        return [(8,16384,k,s) for k in ("near","far","hot","random") for s in (407,613)]
    if phase == "expanded":
        return [(h,65536,k,s) for h in (7,8,9)
                for k in ("pairs","repeat256","uniform","mixed","anchor") for s in (901,1009)]
    if phase == "packing":
        return [(h,n,k,s) for h in (7,8,9) for n in (8192,131072,524288)
                for k in ("pairs","repeat256","uniform","anchor") for s in (311,727)]
    raise ValueError(phase)


def prepare(model, h, n, kind, seed):
    rng = np.random.default_rng(seed)
    d = 1 << h
    if kind in ("near","far","hot","random"):
        f = rng.integers(1,16,(3,d,d),dtype=np.uint8)
        x = rng.integers(d**3,size=(n,4),dtype=np.int32)
        if kind == "near":
            x[1::2] = x[::2]
        if kind == "far":
            z=x.reshape(-1,256,4)
            z[:,128:]=z[:,:128]
        if kind == "hot":
            x[:,:2] &= 7*(1+d+d*d)
    else:
        f = model[f"f{h}"]
        pattern = ("pairs" if kind in ("mixed","anchor","stride")
                   else "uniform" if kind in ("prefix8","shift") else kind)
        x = inputs(model,h,seed,pattern,n)
        if kind in ("stride","shift"):
            z=x[:2048 if kind=="shift" else n].reshape(-1,256,4)
            z[:,128:]=z[:,:128]
        if kind=="prefix8":
            x[:,:2] &= 7*(1+d+d*d)
        if kind == "anchor":
            x[:,:2]=x[0,:2].copy()
        if kind == "mixed":
            use = rng.random(n//2) < .65
            x[1::2][use]=x[::2][use]
    if not (n%1024==0 and f.shape==(3,d,d) and x.shape==(n,4) and
            x.dtype==np.int32 and 0<=x.min()<=x.max()<d**3 and 1<=f.min()<=f.max()<=15):
        raise ValueError("Invalid workload")
    small = f[:,:,::2] | (f[:,:,1::2]<<4)
    expected = (score(x,f,h) % (1<<26)).astype(np.int32)
    return np.ascontiguousarray(x),f,small,expected


def sha(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))
