"""Replay the two binary-label searches and check the rank certificates."""
import argparse
import csv
import json
from itertools import product
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

import overlap
import supports

HERE = Path(__file__).resolve().parent
Q = 1 << 26


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def exact_rank(rows):
    # Eliminate an entire column by integer cross multiplication.
    rows = [list(row) for row in rows]
    rank = 0
    for col in range(len(rows[0])):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        p = rows[rank]
        for i in range(rank + 1, len(rows)):
            rows[i] = [p[col]*a - rows[i][col]*b for a, b in zip(rows[i], p)]
        rank += 1
    return rank


def lift(residual, modular):
    # T=QZ. Check the entire dense lifted tensor, including inconsistent words.
    cells = list(product(range(4), range(4), range(2)))
    assert residual.keys() <= set(cells) and modular.keys() <= set(cells)
    assert sum(x*x for x in residual.values()) <= 4
    values = {}
    for i, j, c in cells:
        key = i, j, c
        bit = int(i == j and i // 2 == c)
        values[key] = Q*bit + residual.get(key, 0) + Q*Q*modular.get(key, 0)
        assert ((values[key] + Q//2)//Q) % Q == bit
        assert abs(values[key]) <= Q*Q
    return tuple(exact_rank([[values[k] for k in cells if k[t] == i]
                             for i in range(n)]) for t, n in enumerate((4, 4, 2)))


def certify(kept):
    expected = set()
    for i, j, u, v in product((0, 1), (2, 3), (-1, 1), (-1, 1)):
        expected.add(((i, i ^ 1, 0, u), (j, j ^ 1, 1, v)))
    assert len(kept) == len(expected) and {e for e, _ in kept} == expected
    rows = []
    for e, profile in kept:
        assert profile == ((0, 1, 0),)
        r = {(i, j, c): v for i, j, c, v in e}
        h = {(j, i, c): v for (i, j, c), v in r.items()}
        a, b, c = lift(r, h)
        assert (a, b, c) == (2, 2, 2)
        rows.append(dict(row0=e[0][0], col0=e[0][1], sign0=e[0][-1],
                         row1=e[1][0], col1=e[1][1], sign1=e[1][-1],
                         rank_A=a, rank_B=b, rank_C=c, cross_mod2=profile[0][1]))
    # The alternate split of the shared bit leaves two independent bits on AB.
    r = {(i, i, 1): 1 for i in (0, 1)}
    h = {(i, i, 0): 1 for i in (2, 3)}
    assert lift(r, h) == (4, 4, 1)
    return rows


def export(out):
    assert overlap.Q == Q
    stats, _, kept = overlap.run()
    for k, counts in enumerate(stats):
        assert counts["total"] == comb(32, k)*2**k + 64*(k == 4)
        assert counts["first"] == (0, 0, 48, 192, 96)[k]
        assert counts["both"] == counts["cross"] == 16*(k == 2)
    write(out/"elimination.csv", [dict(energy=k, **r) for k, r in enumerate(stats)])
    write(out/"survivors.csv", certify(kept))
    tests, witnesses, nonlinear = supports.run()
    write(out/"supports.csv", tests)
    write(out/"permutations.csv", witnesses)
    write(out/"nonlinear.csv", [nonlinear])
    facts = dict(residuals=sum(row["total"] for row in stats),
                 survivors=len(kept), incidence_pairs=sum(row["tested"] for row in tests),
                 relabelings=sum(row["tested"] for row in witnesses),
                 inclusions=sum(row["inclusions"] for row in witnesses),
                 nonaffine=nonlinear["nonlinear_maps"])
    (out/"summary.json").write_text(json.dumps(facts, indent=2)+"\n",
                                    encoding="utf8", newline="\n")
    return facts


def main():
    if not __debug__:
        raise RuntimeError("Leave assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, help="Write a new copy instead of comparing")
    args = ap.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
        facts = export(args.out)
    else:
        old = HERE/"results"
        with TemporaryDirectory() as name:
            tmp = Path(name)
            facts = export(tmp)
            assert {p.name for p in tmp.iterdir()} == {p.name for p in old.iterdir()}
            for path in tmp.iterdir():
                assert path.read_bytes() == (old/path.name).read_bytes(), path.name
    print("Joint label certificate checks passed", facts, flush=True)


if __name__ == "__main__":
    main()
