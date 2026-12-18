"""Fast independent input path for analyzing the checked V9 histograms."""
from collections import Counter
from itertools import groupby
from decimal import Decimal
import csv
from geometry import ROOT, MICRO


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def cases_from(out):
    ids = {int(r["id"]): tuple(int(r[x]) for x in ("offset_16", "warps", "mask"))
           for r in read(out/"catalog.csv")}
    old = {(r["panel"], int(r["case"]), r["plan"]): r
           for r in read(ROOT/"separability/results/v6_candidates.csv")}
    cases = []
    for (panel, k), block in groupby(read(out/"histograms.csv"), key=lambda r:(r["panel"], int(r["case"]))):
        rows = list(block)
        r = rows[0]
        desc = dict(panel=panel, case=k, h=int(r["h"]), n=int(r["n"]), kind=r["kind"], seed=int(r["seed"]))
        plans = []
        for r in rows:
            counts = Counter()
            for word in r["type_counts"].split():
                t, v = map(int, word.split("x"))
                counts[ids[t]] += v
            assert sum(counts.values()) == int(r["labels"])
            recorded = old[panel,k,r["plan"]]
            plans.append(dict(name=r["plan"], counts=counts, geometry=int(Decimal(r["base"])*MICRO),
                hardware=int(Decimal(r["hardware"])*MICRO), g_rank=int(recorded["rank_g"]),
                h_rank=int(recorded["mixed_rank"])))
        assert len(plans) == 10
        cases.append((desc, plans))
    assert len(cases) == 170
    return cases
