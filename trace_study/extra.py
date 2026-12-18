"""Additional fixed-seed CPU panel. No new timing or compilation."""
from geometry import ROOT, save
from trace_inputs import np, load, NAMES, capture, walk
from cases import prepare, sha

PATTERNS = ("pairs", "uniform", "repeat256", "anchor", "mixed", "stride", "prefix8", "shift")
SEEDS = tuple(range(18001, 18017))


def collect(out, ids):
    hw, resources, _, _ = load("confirm_small", ROOT/"planning/results/confirm_small")
    model = dict(np.load(ROOT/"scores/results/model.npz", allow_pickle=False))
    cases, data = [], []
    for h in (7, 8, 9):
        records = []
        for pattern in PATTERNS:
            for seed in SEEDS:
                n, k = 8192, len(cases)
                x, f, _, y = prepare(model, h, n, pattern, seed)
                p = np.array([1, 1 << h, 1 << (2*h)], dtype=np.int64)
                codes = ((x[:2048, None, :]//p[None, :, None]) % (1 << h)).tolist()
                case = dict(panel="new", case=k, h=h, n=n, kind=pattern, seed=seed)
                data.append(dict(**case, input_hash=sha(x), table_hash=sha(f), score_hash=sha(y)))
                plans = []
                for name in NAMES:
                    counts, r = capture(x, h, name, resources[h][name], hw)
                    assert counts == walk(codes, h, name), (k, name)
                    text = " ".join(f"{key}x{v}" for key, v in sorted((ids[t], v) for t, v in counts.items()))
                    records.append(dict(case=k, plan=name, hardware=r["hardware"], geometry=r["geometry"],
                                        type_counts=text))
                    plans.append(dict(name=name, counts=counts, geometry=round(r["geometry"]*1e6),
                                      hardware=round(r["hardware"]*1e6)))
                cases.append((case, plans))
        save(out/f"new_h{h}.csv", records)
        print("Additional panel checked, h =", h, len(records), "candidates", flush=True)
    save(out/"new_inputs.csv", data)
    assert len(cases) == 384
    return cases


def cached(out):
    from saved import read, Counter, Decimal, MICRO
    ids = {int(r["id"]): tuple(int(r[x]) for x in ("offset_16", "warps", "mask"))
           for r in read(out/"catalog.csv")}
    cases = []
    for r in read(out/"new_inputs.csv"):
        assert len(cases) == int(r["case"])
        cases.append((dict(panel="new", case=int(r["case"]), h=int(r["h"]), n=int(r["n"]),
                           kind=r["kind"], seed=int(r["seed"])), []))
    for h in (7, 8, 9):
        for r in read(out/f"new_h{h}.csv"):
            counts = Counter()
            for word in r["type_counts"].split():
                key, v = map(int, word.split("x"))
                counts[ids[key]] += v
            cases[int(r["case"])][1].append(dict(name=r["plan"], counts=counts,
                    geometry=int(Decimal(r["geometry"])*MICRO), hardware=int(Decimal(r["hardware"])*MICRO)))
    assert all([p["name"] for p in plans] == NAMES for _, plans in cases)
    return cases
