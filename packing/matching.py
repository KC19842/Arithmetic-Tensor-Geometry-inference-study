"""CPU-only follow-up on the frozen V5 ordered-pair task."""
import argparse
import csv
from pathlib import Path
import platform
import sys
from time import perf_counter_ns

import numpy as np

HERE = Path(__file__).resolve().parent
V5 = HERE.parent / "scores"
sys.path.insert(0, str(V5))
from task import COUNT, SEEDS, TEST, VALID, WIDTHS, pack, pairs, score, threshold

WARM, TRIALS = 3, 21
POLICIES = ("v5", "val99", "val100")
REFERENCES = ("labels", "top")
RELEASE = HERE / "matching"


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def record(path, rows, verify):
    if verify:
        reference = [{k: str(v) for k, v in row.items()} for row in rows]
        assert read(path) == reference, path
    else:
        with path.open("w", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def compare(ids, digits):
    # Exact equality decision on the specified cached digits.
    a, b, c, d = ids.T
    return (digits[a] == digits[c]) & (digits[b] == digits[d])


def cuts(model, h):
    ids, group = pairs(model["labels"][VALID], 32768, 911)
    truth = group == 0
    values = score(pack(model["codes"][VALID], h)[ids], model[f"f{h}"], h)
    pos = np.sort(values[truth])
    # Inclusive thresholds. Ties at the cutoff are always kept.
    thresholds = dict(v5=threshold(values, truth),
                      val99=int(pos[len(pos)//100]), val100=int(pos[0]))
    rows = []
    for name, cutoff in thresholds.items():
        retained = values >= cutoff
        misses = int((truth & ~retained).sum())
        if name != "v5":
            assert misses <= (len(pos)//100 if name == "val99" else 0)
        rows.append(dict(h=h, policy=name, cutoff=cutoff, n=len(ids),
                         positives=len(pos), misses=misses, kept=int(retained.sum())))
    return thresholds, rows


def confusion(y, target):
    tp, fp = int((y & target).sum()), int((y & ~target).sum())
    tn, fn = int((~y & ~target).sum()), int((~y & target).sum())
    return dict(tp=tp, fp=fp, tn=tn, fn=fn, recall=f"{tp/(tp+fn):.8f}",
                precision=f"{tp/(tp+fp):.8f}", accuracy=f"{(tp+tn)/len(y):.8f}")


def diagnostics(ids, group, model, h, seed, thresholds, v5):
    truth = compare(ids, model["labels"][TEST])
    top = compare(ids, model["top"][TEST])
    assert np.array_equal(group == 0, truth)
    values = score(pack(model["codes"][TEST], h)[ids], model[f"f{h}"], h)
    rows = []
    for name, cutoff in thresholds.items():
        keep = values >= cutoff
        if name == "v5":
            old = v5[h, seed]
            assert int(old["threshold"]) == cutoff
            assert int(old["correct"]) == (truth == keep).sum()
            assert int(old["positive_accept"]) == (truth & keep).sum()
            assert int(old["top1_pair_correct"]) == (truth == top).sum()
            assert int(old["swap_false_accept"]) == (keep & (group == 1)).sum()
            assert int(old["change_false_accept"]) == (keep & (group == 2)).sum()
        for method, pred, ref, target in (
                ("filter", keep, "labels", truth),
                ("filter", keep, "top", top),
                ("then_labels", keep & truth, "labels", truth),
                ("then_top", keep & top, "labels", truth),
                ("direct_top", top, "labels", truth)):
            # The cached classifier baseline is independent of the filter or h.
            if method == "direct_top" and (name != "v5" or h != 9):
                continue
            direct = method == "direct_top"
            rows.append(dict(seed=seed, h=0 if direct else h,
                             policy="none" if direct else name, method=method, reference=ref,
                             n=len(ids), kept=len(ids) if direct else int(keep.sum()),
                             **confusion(pred, target)))
    return rows


def controls(ids, group, model, seed):
    # Cheap screen using one or both equal positions on the cached top-1 pair.
    pred = model["top"][TEST][ids]
    matches = pred[:, :2] == pred[:, 2:]
    top, any_match = matches.all(1), matches.any(1)
    assert np.all(~top | any_match)
    return [dict(seed=seed, policy=name, n=len(ids), kept=int(gate.sum()),
                 missed_top=int((top & ~gate).sum()), **confusion(gate, group == 0))
            for name, gate in (("both", top), ("either", any_match))]


def methods(ids, model, thresholds):
    """Each callable starts from cached IDs, except verification of compacted IDs."""
    codes = pack(model["codes"][TEST], 9)
    table = model["f9"]
    jobs, expected = {}, {}
    for ref in REFERENCES:
        digits = model[ref][TEST]
        jobs["all", "direct", ref] = lambda d=digits: compare(ids, d)
        expected["all", "direct", ref] = compare(ids, digits)
    for name, cutoff in thresholds.items():
        def filter_only(c=cutoff):
            return score(codes[ids], table, 9) >= c
        mask = filter_only()
        compact = ids[mask]
        jobs[name, "filter", "none"] = filter_only
        expected[name, "filter", "none"] = mask
        for ref in REFERENCES:
            digits = model[ref][TEST]
            jobs[name, "kept", ref] = lambda x=compact, d=digits: compare(x, d)
            expected[name, "kept", ref] = expected["all", "direct", ref][mask]

            def pipeline(f=filter_only, d=digits):
                gate = f()
                out = np.zeros(len(ids), dtype=bool)
                out[gate] = compare(ids[gate], d)
                return out
            jobs[name, "pipeline", ref] = pipeline
            expected[name, "pipeline", ref] = expected["all", "direct", ref] & mask
    return jobs, expected


def benchmark(ids, model, seed, thresholds, recorded):
    jobs, expected = methods(ids, model, thresholds)
    keys = list(jobs)
    rng = np.random.default_rng(58211 + seed)
    raw = []
    if recorded is not None:
        for key, job in jobs.items():
            assert np.array_equal(job(), expected[key]), key
    for trial in range(-WARM, TRIALS):
        for order, index in enumerate(rng.permutation(len(keys))):
            key = keys[index]
            if recorded is None:
                job = jobs[key]
                start = perf_counter_ns()
                result = job()
                cost = perf_counter_ns() - start
                assert np.array_equal(result, expected[key]), key
                if trial < 0:
                    continue
            elif trial < 0:
                continue
            else:
                cost = int(recorded[len(raw)]["ns"])
            assert cost > 0
            raw.append(dict(seed=seed, trial=trial, order=order, policy=key[0],
                            path=key[1], reference=key[2], ns=cost))
    return raw


def summarize(data, metrics):
    timings = {(int(r["seed"]), int(r["trial"]), r["policy"], r["path"], r["reference"]):
               int(r["ns"]) for r in data}

    def times(name, method, ref):
        return np.array([[timings[s,t,name,method,ref] for t in range(TRIALS)] for s in SEEDS])

    def us(x):
        return f"{np.median(x)/1000:.3f}"

    rng = np.random.default_rng(871)
    idx = rng.integers(TRIALS, size=(4000, len(SEEDS), TRIALS))
    rows = []
    for name in POLICIES:
        filt = times(name, "filter", "none")
        counts = {r["seed"]:r["kept"] for r in metrics if r["h"] == 9 and r["policy"] == name}
        dropped = np.array([COUNT-counts[s] for s in SEEDS])[:, None]
        for ref in REFERENCES:
            all_rows = times("all", "direct", ref)
            kept = times(name, "kept", ref)
            full = times(name, "pipeline", ref)
            relative = full / all_rows
            draws = relative[np.arange(len(SEEDS))[None,:,None],idx]
            low, high = np.quantile(np.median(draws, axis=(1,2)), [.025,.975])
            # Additional identical serial cost per verified candidate needed to break even.
            delta = (full - all_rows) / dropped
            rows.append(dict(policy=name, reference=ref, filter_us=us(filt),
                             direct_us=us(all_rows), kept_only_us=us(kept), pipeline_us=us(full),
                             pipeline_over_direct=f"{np.median(relative):.4f}",
                             lo95=f"{low:.4f}", hi95=f"{high:.4f}",
                             extra_ns_per_verified=f"{np.median(delta):.3f}"))
    return rows


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    out = a.out or (RELEASE if a.verify else HERE/"rerun"/"matching")
    if not a.verify:
        out.mkdir(parents=True, exist_ok=True)
        record(out/"environment.csv", [dict(system=platform.system(), python=platform.python_version(),
                                            numpy=np.__version__, processor=platform.processor(),
                                            warmups=WARM, trials=TRIALS)], False)
    with np.load(V5/"results/model.npz", allow_pickle=False) as f:
        model = dict(f)
    v5 = {(int(r["h"]), int(r["seed"])):r for r in read(V5/"results/quality.csv")
          if r["q"] == "26" and r["sign"] == "-1"}
    cutoff, validation = {}, []
    for h in WIDTHS:
        cutoff[h], rows = cuts(model, h)
        validation.extend(rows)
    record(out/"validation.csv", validation, a.verify)
    raw, metrics, baseline = [], [], []
    previous = read(out/"raw.csv") if a.verify else []
    for seed in SEEDS:
        ids, group = pairs(model["labels"][TEST], COUNT, seed)
        baseline.extend(controls(ids, group, model, seed))
        for h in WIDTHS:
            metrics.extend(diagnostics(ids, group, model, h, seed, cutoff[h], v5))
        captured = [r for r in previous if int(r["seed"]) == seed] if a.verify else None
        raw.extend(benchmark(ids, model, seed, cutoff[9], captured))
    record(out/"quality.csv", metrics, a.verify)
    record(out/"controls.csv", baseline, a.verify)
    record(out/"raw.csv", raw, a.verify)
    record(out/"timing.csv", summarize(raw, metrics), a.verify)
    print("Matching study", "verified" if a.verify else "measured", len(raw), "CPU timings")


if __name__ == "__main__":
    main()
