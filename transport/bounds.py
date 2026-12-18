"""Exact bit lower bounds for integer linear intermediates, without floating-point logs."""
from itertools import combinations_with_replacement
from math import gcd, prod
from pathlib import Path
import csv

D, S, Q = 16, 32, 1 << 26
M = S*Q
HADAMARD = (S+1)**2 + 1


def save(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        c = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        c.writeheader()
        c.writerows(rows)


def cardinality(a):
    """Exact reachable sums. Bit i is on precisely when sum i is reachable."""
    bits = 1
    for v in a:
        out = 0
        for i in range(16):
            out |= bits << (i*v)
        bits = out
    return bits.bit_count()


def image_table(out):
    rows, maxima = [], {}
    for w in range(4, 8):
        candidates = []
        # Residue growth bounds give both inequalities. No truncation by observed norms.
        max_coeff = 2**w//16
        for size in range(1, min(D, (2**w-1)//15)+1):
            high = min(max_coeff, (2**w-1)//15+1-size)
            for a in combinations_with_replacement(range(1, high+1), size):
                if gcd(*a) != 1:
                    continue
                k = cardinality(a)
                v = sum(c*c for c in a)
                rows.append(dict(bits=w, primitive_row=" ".join(map(str, a)), distinct=k,
                                 feasible=int(k <= 2**w), squared_norm=v))
                if k <= 2**w:
                    candidates.append(v)
        maxima[w] = max(candidates)
    assert list(maxima.values()) == [1, 2, 10, 50]
    save(out / "small_alphabets.csv", rows)
    return {**maxima, 8: HADAMARD}


def interval_table():
    # Divide each channel by the gcd of its coefficients. At least two nonzeros
    # are needed if the primitive one-norm is greater than one.
    return {w: min(HADAMARD, 1+((2**w-1)//15-1)**2) for w in range(4, 10)}


def energy_eligible(bits, h, cost, table):
    # At K=6h the directed-path classification applies. Short rows can touch
    # only the two final symbols of each path and the isolated coordinates.
    isolated = D-7*h
    cutoff = 8 if cost == "image" else 9
    short = [b for b in bits if b < cutoff]
    k = len(short)
    if k > isolated+h:
        return False
    return prod(table[b] for b in short) >= S**(2*max(0, k-isolated))


def enumerate_bounds(out):
    tables = dict(image=image_table(out), interval=interval_table())
    scans, result = [], []
    for mode, table in tables.items():
        assert table[max(table)] == HADAMARD
        for h in (0, 1, 2):
            r = D-h
            goal = M**(2*h)
            cases = {}
            for widths in combinations_with_replacement(table, r):
                bits = sum(widths)
                top = prod(table[w] for w in widths)*HADAMARD**h
                data = cases.setdefault(bits, [0, 0, 0, 0, ""])
                data[0] += 1
                if top > data[3]:
                    data[3], data[4] = top, " ".join(map(str, widths))
                if top >= goal:
                    data[1] += 1
                    data[2] += energy_eligible(widths, h, mode, table)
            lower = min(n for n, val in cases.items() if val[1])
            sharp = min(n for n, val in cases.items() if val[2])
            # Independently reproduce the unrestricted lower bound by dynamic programming
            # over labeled rows. No enumeration of sorted partitions is used here.
            dp = {0: HADAMARD**h}
            for _ in range(r):
                nxt = {}
                for n, p in dp.items():
                    for b, v in table.items():
                        nxt[n+b] = max(nxt.get(n+b, 0), p*v)
                dp = nxt
            assert dp == {k: v[3] for k, v in cases.items()}
            assert min(n for n, p in dp.items() if p >= goal) == lower
            assert lower == dict(image=(64, 82, 98), interval=(64, 86, 108))[mode][h]
            assert sharp == D*4 + (20 if mode == "image" else 26)*h
            assert sharp == (D-7*h)*4+6*h*(8 if mode == "image" else 9)
            for n, (count, passed, limited, peak, example) in sorted(cases.items()):
                scans.append(dict(scheme=mode, channels=r, bits=n, multisets=count, determinant_pass=passed,
                    minimum_energy_pass=limited, max_squared_bound=peak, required=goal, maximizing_widths=example))
            assert (lower+31)//32 == (sharp+31)//32
            result.append(dict(scheme=mode, channels=r, any_energy_lower=lower, minimum_energy=6*h,
                               minimum_energy_lower=sharp, upper=sharp, min_words=(lower+31)//32))
    save(out / "width_search.csv", scans)
    save(out / "storage.csv", result)
    return result, sum(r["multisets"] for r in scans)


if __name__ == "__main__":
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        print(enumerate_bounds(Path(tmp)))
