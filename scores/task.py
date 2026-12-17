"""Held-out ordered-pair classification. These are decision diagnostics, not a loss contract."""
from pathlib import Path
import csv
import numpy as np
from fit import WIDTHS

HERE = Path(__file__).resolve().parent
SEEDS = (121, 306)
COUNT = 65536
TEST = slice(1000, None)
VALID = slice(None, 1000)


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pairs(labels, count, seed):
    """Half ordered repeats, a quarter swaps and a quarter substitutions."""
    if count % 4:
        raise ValueError("Batch size must be divisible by 4")
    rng = np.random.default_rng(seed)
    a, b, c = rng.random((count, 10)).argsort(axis=1)[:, :3].T
    group = rng.permutation(np.repeat(np.arange(3), [count//2, count//4, count//4]))
    u = np.where(group == 1, b, a)
    v = np.where(group == 1, a, b)
    left = rng.integers(2, size=count)
    u[(group == 2) & (left == 0)] = c[(group == 2) & (left == 0)]
    v[(group == 2) & (left == 1)] = c[(group == 2) & (left == 1)]
    digits = np.stack([a,b,u,v], axis=1)
    idx = np.empty_like(digits)
    for digit in range(10):
        mask = digits == digit
        idx[mask] = rng.choice(np.flatnonzero(labels == digit), size=mask.sum())
    # Different handwriting for each within-query repeat of the same digit.
    for col in (2,3):
        while True:
            dup = (idx[:, col:col+1] == idx[:, :2]).any(1)
            if not dup.any():
                break
            for d in range(10):
                mask = dup & (digits[:, col] == d)
                idx[mask, col] = rng.choice(np.flatnonzero(labels == d), size=mask.sum())
    return idx, group


def pack(fields, h):
    z = fields.astype(np.int32) >> (max(WIDTHS)-h)
    return z[:, 0] | (z[:, 1] << h) | (z[:, 2] << (2*h))


def score(x, tables, h, sign=-1):
    def product(a, b):
        value = np.ones(len(x), np.int64)
        mask = (1 << h)-1
        for field, mat in enumerate(tables):
            value *= mat[(a >> (field*h)) & mask, (b >> (field*h)) & mask]
        return value
    i,j,k,l = x.T
    return 2*product(i,k)*product(j,l) + sign*product(i,l)*product(j,k)


def threshold(scores, truth):
    # Choose the smallest observed inclusive cutoff minimizing validation errors.
    values, index = np.unique(scores, return_inverse=True)
    delta = np.bincount(index, weights=2*truth.astype(int)-1)
    return int(np.r_[values,values[-1]+1][np.argmin(np.r_[0,delta.cumsum()])])


def diagnostics(model, sign=-1):
    rows = []
    vi, vg = pairs(model["labels"][VALID], 32768, 911)
    cases = {seed:pairs(model["labels"][TEST], COUNT, seed) for seed in SEEDS}
    for h in WIDTHS:
        tables = model[f"f{h}"]
        codes = pack(model["codes"], h)
        valid = score(codes[VALID][vi], tables, h, sign)
        for seed, (ids, group) in cases.items():
            truth = group == 0
            x = codes[TEST][ids]
            y = score(x, tables, h, sign)
            p = model["top"][TEST][ids]
            top_match = (p[:, :2] == p[:, 2:]).all(1)
            distinct = np.all(np.diff(np.sort(x, axis=1), axis=1) != 0, axis=1)
            for q in ((1,2,26) if sign == -1 else (26,)):
                mask = (1 << q)-1
                cut = threshold(valid if q == 26 else valid & mask, vg == 0)
                pred = (y if q == 26 else y & mask) >= cut
                rows.append(dict(h=h, sign=sign, seed=seed, q=q, queries=len(x), threshold=cut,
                    correct=int((pred == truth).sum()), positive_accept=int(pred[truth].sum()),
                    swap_false_accept=int(pred[group == 1].sum()),
                    change_false_accept=int(pred[group == 2].sum()),
                    top1_pair_correct=int((top_match == truth).sum()),
                    same_code_pair_correct=int((((x[:,:2] == x[:,2:]).all(1)) == truth).sum()),
                    unique_test_codes=len(np.unique(codes[TEST])),
                    distinct_quads=int(distinct.sum()),
                    scores_on_distinct=len(np.unique(y[distinct] & mask))))
    return rows


def inputs(model, h, seed, kind, count):
    if kind == "uniform":
        return np.random.default_rng(seed).integers(1 << (3*h), size=(count,4), dtype=np.int32)
    ix,_ = pairs(model["labels"][TEST], 256 if kind == "repeat256" else count, seed)
    x = pack(model["codes"][TEST], h)[ix]
    if kind == "repeat256":
        x = np.tile(x, (count//256, 1))
    return np.ascontiguousarray(x)
