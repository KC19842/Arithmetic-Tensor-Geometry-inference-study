"""Vary the sample seed without retuning the threshold or reading any new device timings."""
from collections import defaultdict
from functools import lru_cache
import numpy as np
import selector
import synthetic

SEEDS = tuple(range(91001, 91065))
METHODS = ("stratified", "uniform")


@lru_cache(maxsize=8)
def bank(n, rule):
    return np.stack([selector.sample(n, rule, seed)[0] for seed in SEEDS])


def votes(x, method):
    """Matches are evaluated directly at the sampled starts. One row per seed."""
    key = x.view(np.int64)[:, 0]
    start = bank(len(x), method)
    return np.count_nonzero(key[start] == key[start+selector.LAG], axis=1)


def sensitivity(out, save, read, model, panels, root):
    raw = []
    stream_stats = defaultdict(list)
    for size in (8192, 65536):
        for seed in range(35101, 35133):
            for kind, x in synthetic.generate(size, seed):
                count, n = selector.matches(x, "full")
                for method in METHODS:
                    k = votes(x, method)
                    error = abs(k/selector.BUDGET-count/n)
                    agreement = (k*16 >= selector.BUDGET) == (count*16 >= n)
                    stream_stats["targeted" if kind == "adversary" else "ordinary", method].append(
                        np.stack((error, agreement)))
    for (kind, method), values in sorted(stream_stats.items()):
        err, agree = np.asarray(values).mean(axis=0)
        for idx, seed in enumerate(SEEDS):
            raw.append(dict(panel=kind, method=method, seed=seed, cases=len(values),
                            full_agreement=round(float(agree[idx]), 7), mae=round(float(err[idx]), 7),
                            loss_gt_5pct="", prefix_ratio=""))
    for panel, jobs, build in panels:
        us = {(int(r["case"]), r["plan"]): float(r["gpu_us"])
              for r in read(root / "packing" / panel / "summary.csv")}
        data = defaultdict(list)
        for k, job in enumerate(jobs):
            x = build(model, job)[0]
            base = us[k, selector.choose(x, "prefix")]
            best = min(us[k, p] for p in ("packed", "triangular", "blocked"))
            count, n = selector.matches(x, "full")
            for method in METHODS:
                hits = votes(x, method)
                packed = hits*16 >= selector.BUDGET
                sel = np.where(packed, us[k, "packed"], us[k, "triangular"])
                data[method].append(np.stack((packed == (count*16 >= n), sel > 1.05*best, np.log(base/sel))))
        for method in METHODS:
            agree, loss, contrast = np.asarray(data[method]).sum(axis=0)
            for idx, seed in enumerate(SEEDS):
                raw.append(dict(panel=panel, method=method, seed=seed, cases=len(jobs),
                                full_agreement=round(float(agree[idx]/len(jobs)), 7), mae="",
                                loss_gt_5pct=int(loss[idx]), prefix_ratio=round(float(
                                    np.exp(contrast[idx]/len(jobs))), 7)))
    save(out / "seeds.csv", raw)
