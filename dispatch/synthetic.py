"""Independent checks of sampling bias. The target is a full scan, never a runtime."""
from collections import defaultdict
import numpy as np
from selector import RULES, BUDGET, LAG, sample, matches, choose

PATTERNS = ("unique", "constant", "prefix", "suffix", "change", "anchor", "periodic", "adversary")


def generate(n, seed):
    rng = np.random.default_rng(seed)
    base = rng.integers(1 << 22, size=(n, 4), dtype=np.int32)
    length = int(n*rng.uniform(.02, .36))
    for kind in PATTERNS:
        x = base.copy()
        if kind == "unique":
            x[:, 0] = np.arange(n)
        elif kind == "constant":
            x[:, :2] = 1
        elif kind == "prefix":
            x[:length, :2] = 1
        elif kind == "suffix":
            x[-length:, :2] = 1
        elif kind == "change":
            p = np.repeat(rng.uniform(0, .65, size=8), n//8)
            x[rng.random(n) < p, :2] = 1
        elif kind == "anchor":
            x[rng.random(n) < rng.uniform(.08, .5), :2] = 1
        elif kind == "periodic":
            period = int(rng.choice([64, 128, 256, 512]))
            x[(np.arange(n)+rng.integers(period)) % period < period//2, :2] = 1
        elif kind == "adversary":
            left, right = sample(n)
            # Every inspected pair matches. The population is still mostly independent.
            x[left, :2] = x[right, :2] = 1
        yield kind, x


def check():
    for n in (293, 294, 512, 1024, 2049, 65536, 262144):
        for rule in ("midpoint", "stratified", "uniform"):
            i, j = sample(n, rule)
            assert len(set(i)) == BUDGET and min(i) >= 0 and max(j) < n and np.all(j-i == LAG)
        a = np.random.default_rng(n).integers(-4, 4, (n, 4), dtype=np.int32)
        for x in (a, a[::-1], a[:, ::-1], np.asfortranarray(a)):
            for rule in RULES:
                if rule in ("prefix", "full"):
                    i = np.arange(BUDGET if rule == "prefix" else n-LAG)
                    j = i+LAG
                else:
                    i, j = sample(n, rule)
                hits = np.count_nonzero(np.all(x[i, :2] == x[j, :2], axis=1))
                assert matches(x, rule) == (hits, len(i))
                assert choose(x, rule) == ("packed" if 16*hits >= len(i) else "triangular")
    assert choose(np.zeros((292, 4), np.int32)) == "packed"


def evaluate(out, save):
    check()
    cases, results = [], []
    stats = defaultdict(list)
    for n in (8192, 65536):
        for seed in range(35101, 35133):
            for kind, x in generate(n, seed):
                truth, size = matches(x, "full")
                assert truth == np.count_nonzero(np.all(x[:-LAG, :2] == x[LAG:, :2], axis=1))
                row = dict(n=n, seed=seed, kind=kind, reference=truth, starts=size)
                for method in RULES[:-1]:
                    k, l = matches(x, method)
                    row[method] = k
                    record = (abs(k/l - truth/size), int((16*k >= l) == (16*truth >= size)))
                    stats[kind, method].append(record)
                    if kind != "adversary":
                        stats["ordinary", method].append(record)
                cases.append(row)
    for (kind, rule), a in sorted(stats.items()):
        errors, ok = np.array(a).T
        results.append(dict(kind=kind, rule=rule, n=len(a), mae=round(float(errors.mean()), 8),
                            worst=round(float(errors.max()), 8), correct=int(ok.sum())))
    save(out / "synthetic.csv", cases)
    save(out / "sampling.csv", results)
    return len(cases)
