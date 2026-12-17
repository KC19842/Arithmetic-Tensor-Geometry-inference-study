"""CPU-only, deterministic arithmetic decision ablation. See ARITHMETIC.md."""
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path

if __package__:
    from .arithmetic import rectangle, restricted_rank, retrieval_test, two_error
else:
    from arithmetic import rectangle, restricted_rank, retrieval_test, two_error


BITS = (4, 12, 20, 21, 24, 32, 48, 64)
ERRORS = (0., .004, .01, .02, .1, .3, .5)
GRIDS = ((0, 8), (1, 7), (1, 31), (4, 12), (8, 8))
ARMS = {"off": (0, 0), "geometry": (1, 0), "arithmetic": (0, 1), "joint": (1, 1)}


def decide(bits, tolerance, grid, arm):
    """Never transfer a rank/correlation test on X to the lifted X+G."""
    d = 1 << bits
    geo, arith = ARMS[arm]
    b, q = grid if grid is not None else (None, None)
    row = dict(mode="raw" if grid is None else "wrapped", bits=bits, d=d, m=d, v=d,
               b=b, q=q, tolerance=tolerance, exact=int(tolerance == 0), arm=arm,
               geometry=geo, arithmetic=arith, rule="", excluded=0, rank_floor=None,
               real_floor=None, normalized_gap=None, effective_b=None, alpha=None,
               beta=None, theta=None, entropy=None, margin=None)
    if grid is None:
        # Same ordinary restricted-rank comparator in each raw-score arm.
        rank = restricted_rank(bits,d,d)
        row.update(rank_floor=rank, excluded=int(rank > tolerance+1e-10),
                   rule="restricted rank")
        if geo:
            out = retrieval_test(bits,d,d,tolerance)
            row.update(normalized_gap=out["normalized_gap"], real_floor=out["real_floor"],
                       excluded=int(out["excluded"] or row["excluded"]),
                       rule="restricted rank plus correlation")
        return row
    if geo:
        row["normalized_gap"] = rectangle(bits,d,d)["normalized_gap"]
    if not arith:
        row["rule"] = "abstain: modular lifts allowed"
        return row
    # Exact decoding forces X=Y-G integral even if the original grid is finer.
    effective_b = 0 if tolerance == 0 else b
    row["effective_b"] = effective_b
    result = two_error(row["normalized_gap"] or 0., tolerance, effective_b, q)
    for field in ("alpha", "beta", "theta", "entropy"):
        row[field] = result[field]
    if geo:
        row.update(margin=result["margin"], excluded=int(result["excluded"]),
                   rule="two-error inequality" if result["applicable"] else "abstain: theta <= 0")
    else:
        row["rule"] = "abstain: no geometric gap supplied"
    return row


def cases():
    for bits, tol, grid in product(BITS, ERRORS, (None, *GRIDS)):
        arms = {label: decide(bits, tol, grid, label) for label in ARMS}
        for row in arms.values():
            for other in ("off", "geometry", "arithmetic"):
                row["changed_vs_"+other] = int(row["excluded"] != arms[other]["excluded"])
            yield row


def materialized_check():
    """Exhaust all 16 cells with two rank-two banks using exact rationals."""
    norm_y, norm_err = 0, 0
    wraps = 0
    for i,j,k,l in product(range(2), repeat=4):
        # First bank covers query field i=0, second covers i=1.
        a = sum((i == 0 and j == t)*(k == 0 and l == t) for t in range(2))
        c = sum((i == 1 and l == t)*(j == t and k == 1) for t in range(2))
        y = int(i == k and j == l)
        # Round (8+1.06) * (a+c) to 4 fractional bits, then wrap at 8.
        raw_units = round(16*Fraction(906,100)*(a+c))
        x = Fraction(raw_units, 16)
        decoded = Fraction(raw_units % 128, 16)
        g = decoded-x
        residual = y-decoded
        if g % 8 or y != x+g+residual:
            raise AssertionError("Invalid decomposition")
        norm_y += y*y
        norm_err += residual*residual
        wraps += int(g != 0)
    check = decide(1, 1/16, (4,3), "joint")
    if norm_err/norm_y != Fraction(1,256) or wraps != 4 or check["excluded"]:
        raise AssertionError("A realizable score was incorrectly excluded.")
    return dict(cells=16, wraps=wraps, relative_error=1/16, excluded=check["excluded"])


def run():
    print("Exact-rational check", materialized_check())
    rows = list(cases())
    for row in rows:
        if row["mode"] == "raw":
            if row["rank_floor"] or (row["arm"] == "joint" and row["changed_vs_geometry"]):
                raise AssertionError("Unexpected raw-score decision.")
        elif row["arm"] != "joint" and row["excluded"]:
            raise AssertionError("An inapplicable test produced an exclusion.")
        elif row["arm"] == "joint" and row["exact"]:
            if bool(row["excluded"]) != (row["bits"] >= 21):
                raise AssertionError("The exact-threshold boundary changed.")
    if restricted_rank(6,1,1) <= .9:
        raise AssertionError("Restricted rank positive control failed.")
    for mode in ("raw", "wrapped"):
        for exact in (1, 0):
            subset = [r for r in rows if r["mode"] == mode and r["exact"] == exact]
            counts = {k: sum(r["excluded"] for r in subset if r["arm"] == k) for k in ARMS}
            print(mode, "exact" if exact else "nonzero", len(subset)//4, counts)
    for b, q in GRIDS:
        subset = [r for r in rows if r["arm"] == "joint" and not r["exact"]
                  and r["b"] == b and r["q"] == q]
        print("Nonzero thresholds", b, q, sum(r["excluded"] for r in subset), len(subset))
    path = Path(__file__).resolve().parent/"results"/"arithmetic_ablation.csv"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    run()
