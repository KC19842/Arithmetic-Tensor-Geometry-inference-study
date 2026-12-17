"""Regenerate the finite panel and measure host-side screening separately."""
import argparse
import time
import numpy as np
from math import prod
from planner import binary_rank, field_ranks, square, log_endpoints, screen
from task import HERE, Path, TEST, WIDTHS, diagnostics, save_csv

HALVES = (1,2,3,4,6,8,10,12,16)
BUDGETS = ((0,0), (1024,0), (1024,1), (256,0))


def catalog_rank(model, h):
    """Independent catalog control. Materialize only the small observed binary kernel."""
    fields = np.unique(model["codes"][TEST] >> (max(WIDTHS)-h), axis=0)
    f = model[f"f{h}"]
    parity = np.ones((len(fields), len(fields)), np.uint8)
    for start in range(0, len(fields), 256):
        block = parity[start:start+256]
        for v, mat in zip(fields.T, f):
            block &= mat[v[start:start+256, None], v[None,:]]
    return len(fields), binary_rank(parity)


def rank_mod_prime(a, p=65521):
    """A nonvanishing minor over this prime also gives an ordinary real rank floor."""
    mat = a.astype(np.int64)
    n = 0
    for j in range(mat.shape[1]):
        idx = np.flatnonzero(mat[n:, j])
        if not len(idx):
            continue
        i = n+idx[0]
        mat[[i,n]] = mat[[n,i]]
        pivot = mat[n, j:]*pow(int(mat[n,j]), -1, p) % p
        mat[n+1:, j:] = (mat[n+1:, j:]-mat[n+1:, j,None]*pivot) % p
        n += 1
    return n


def examine(h, ranks):
    d = 1 << (3*h)
    r = prod(ranks)
    rows = []
    for q in (1,2,26):
        for den, b in BUDGETS:
            for half in HALVES:
                capacity = d*half//2
                budget = (d//den)**2 if den else 0
                a = screen(r, capacity, q, budget, b)
                capped = screen(r, capacity, q, budget, b, 1 << (h+3))
                rows.append(dict(h=h, d=d, r=r, q=q, b=b, denominator=den, budget2=budget,
                                 K_over_d=half/2, K=capacity, **a,
                                 rho=1 << (h+3), capped_decision=capped["decision"]))
    return rows


def analyze(model, out, timing=False):
    out.mkdir(exist_ok=True, parents=True)
    rows, control, costs = [], [], []
    for h in WIDTHS:
        f = model[f"f{h}"]
        ranks = field_ranks(f)
        ordinary = tuple(rank_mod_prime(a) for a in f)
        real_floor = max(prod(ranks), prod(ordinary))
        for row in examine(h, ranks):
            # Separate G=0 experiment with the unwrapped signed target, for every q.
            low, high = square(real_floor, row["K"])
            row["no_wrap_rank_floor"] = real_floor
            row["no_wrap_square_reject"] = int(low > high + row["support"]*row["scale"])
            rows.append(row)
        size, r = catalog_rank(model, h)
        c = screen(r, r, 26)
        control.append(dict(h=h, low=ranks[0], mid=ranks[1], high=ranks[2],
                            full_rank2=prod(ranks), prime_low=ordinary[0], prime_mid=ordinary[1],
                            prime_high=ordinary[2], catalog_codes=size, catalog_rank2=r,
                            catalog_K=r, catalog_at_rank=c["decision"], table_bytes=f.nbytes))
        if timing:
            for trial in range(-3, 21):
                log_endpoints.cache_clear()
                square.cache_clear()
                start = time.perf_counter_ns()
                calculated = field_ranks(f)
                middle = time.perf_counter_ns()
                examine(h, calculated)
                end = time.perf_counter_ns()
                if trial >= 0:
                    costs.append(dict(h=h,trial=trial,rank_us=(middle-start)/1000,
                                      panel_us=(end-middle)/1000))
    save_csv(out/"catalog.csv", control)
    save_csv(out/"panel.csv", rows)
    save_csv(out/"quality.csv", diagnostics(model, 1) + diagnostics(model))
    if timing:
        save_csv(out/"planning.csv", costs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model", type=Path, default=HERE/"results/model.npz")
    p.add_argument("--out", type=Path, default=HERE/"rerun")
    a = p.parse_args()
    analyze(dict(np.load(a.model, allow_pickle=False)), a.out, True)
