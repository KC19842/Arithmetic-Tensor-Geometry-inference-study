"""Retrospective CPU-only dispatch study. With no arguments, reproduce the saved evidence."""
import argparse
import csv
from pathlib import Path
import platform
from tempfile import TemporaryDirectory
from time import perf_counter_ns
import sys
import numpy as np
import selector
import synthetic
from sensitivity import sensitivity

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "dispatch"
sys.path.insert(0, str(ROOT / "packing"))
import adaptive
import symmetry
from cases import read, sha

RULES = selector.RULES
REPEAT, WARM, TRIALS = 8, 3, 15
SIZES = (65536, 262144)
ORDER_SEED = 66319


def save(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        c = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        c.writeheader()
        c.writerows(rows)


def measure(func):
    start = perf_counter_ns()
    for _ in range(REPEAT):
        func()
    return perf_counter_ns()-start


def geo(x):
    return round(float(np.exp(np.log(x).mean())), 8)


def summaries(out, all_cases):
    stats = []
    for group in ("symmetry", "adaptive", "adaptive_shift", "adaptive_other", "both"):
        if group.startswith("adaptive_"):
            cases = [r for r in all_cases if r["panel"] == "adaptive"
                     and (r["kind"] == "shift") == group.endswith("shift")]
        else:
            cases = [r for r in all_cases if r["panel"] == group or group == "both"]
        methods = list(dict.fromkeys(r["rule"] for r in cases))
        for method in methods:
            rows = [r for r in cases if r["rule"] == method]
            groups = sorted({(r["panel"], r["kind"]) for r in rows})
            contrasts = [geo([r["prefix_over_selected"] for r in rows
                          if (r["panel"], r["kind"]) == k]) for k in groups]
            # Descriptive equal-pattern interval. The case-weighted point estimate is separate.
            values = np.random.default_rng(88511).choice(contrasts, (5000, len(contrasts)))
            ci = np.exp(np.quantile(np.log(values).mean(axis=1), [.025, .975]))
            stats.append(dict(group=group, rule=method, cases=len(rows),
                disagreements=sum(r["different_prefix"] for r in rows),
                loss_gt_5pct=sum(r["vs_three"] > 1.05 for r in rows),
                full_agree=sum(r["full_agree"] for r in rows),
                vs_three=geo([r["vs_three"] for r in rows]),
                vs_four=geo([r["vs_four"] for r in rows]),
                prefix_ratio=geo([r["prefix_over_selected"] for r in rows]),
                pattern_ratio=geo(contrasts),
                pattern_lo=round(float(ci[0]), 8) if len(groups) > 1 else "",
                pattern_hi=round(float(ci[1]), 8) if len(groups) > 1 else "",
                cpu_us=round(float(np.median([r["decision_us"] for r in rows])), 4),
                init_us=round(float(np.median([r["index_us"] for r in rows])), 4),
                **{f"prefix_over_{n}": geo([r[f"ratio_{n}"] for r in rows]) for n in (1, 10, 100, 1000)}))
    save(out / "summary.csv", stats)


def assess(out, src=None):
    out.mkdir(exist_ok=True, parents=True)
    synth = synthetic.evaluate(out, save)
    rng = np.random.default_rng(ORDER_SEED)
    raw = []
    incoming = iter(read(src / "cpu.csv")) if src else iter(())
    results = []
    model = dict(np.load(ROOT / "scores/results/model.npz", allow_pickle=False))

    def block(panel, k, funcs):
        sampled = {p: [] for p in funcs}
        for trial in range(-WARM, TRIALS):
            for pos, name in enumerate(rng.permutation(list(funcs))):
                if src is None:
                    ns = measure(funcs[name])
                if trial < 0:
                    continue
                if src is not None:
                    rec = next(incoming)
                    assert (panel, k, trial, pos, name) == (rec["panel"], int(rec["case"]),
                            int(rec["trial"]), int(rec["pos"]), rec["rule"])
                    ns = int(rec["ns"])
                assert ns > 0
                raw.append(dict(panel=panel, case=k, trial=trial, pos=pos, rule=name, ns=ns))
                sampled[name].append(ns)
        return {p: float(np.median(v))/(1000*REPEAT) for p, v in sampled.items()}

    init = {}
    for n in SIZES:
        init[n] = block("setup", n, {p: (lambda r=p: selector.sample(n, r)) for p in RULES[1:-1]})
    panels = (("adaptive", adaptive.tasks(), adaptive.build), ("symmetry", symmetry.tasks(), symmetry.create))
    for panel, jobs, build in panels:
        data = ROOT / "packing" / panel
        hashes = {(int(r["case"]), r["plan"]): r for r in read(data / "checks.csv")}
        records = {(int(r["case"]), r["plan"]): r for r in read(data / "summary.csv")}
        events = {}
        for r in read(data / "events.csv"):
            if int(r["trial"]) >= 5:
                events.setdefault((int(r["case"]), r["plan"]), []).append(float(r["us"]))
        old = read(data / "decision.csv") if panel == "adaptive" else None
        for k in rng.permutation(len(jobs)):
            k = int(k)
            h, n, kind, seed = jobs[k]
            x, f, _, y = build(model, jobs[k])
            assert np.array_equal(f, f.transpose(0, 2, 1))
            digest = sha(x), sha(f), sha(y)
            us, conversion = {}, {}
            for plan in symmetry.PLANS:
                rec = hashes[k, plan]
                assert (rec["input_hash"], rec["table_hash"], rec["output_hash"]) == digest
                r = records[k, plan]
                us[plan], conversion[plan] = float(r["gpu_us"]), float(r["conversion_us"])
                assert len(events[k, plan]) == 15 and np.median(events[k, plan]) == us[plan]
            chosen = {r: selector.choose(x, r) for r in RULES}
            assert adaptive.choose(x) == chosen["prefix"]
            if old is not None:
                assert int(old[k]["case"]) == k and chosen["prefix"] == old[k]["choice"]
            funcs = {r: (lambda method=r: selector.choose(x, method)) for r in RULES}
            funcs["prefix"] = lambda: adaptive.choose(x)
            costs = block(panel, k, funcs)
            chosen.update({p: p for p in ("packed", "triangular", "blocked")})
            old_plan = chosen["prefix"]
            best_three = min(us[p] for p in ("packed", "triangular", "blocked"))
            for rule, plan in chosen.items():
                index = init[n].get(rule, 0)
                decision = costs.get(rule, 0)
                rows = dict(panel=panel, case=k, h=h, n=n, kind=kind, seed=seed, rule=rule, plan=plan,
                    different_prefix=int(plan != old_plan), full_agree=int(plan == chosen["full"]),
                    gpu_us=us[plan], decision_us=decision, index_us=index, conversion_us=conversion[plan],
                    vs_three=round(us[plan]/best_three, 9), vs_four=round(us[plan]/min(us.values()), 9),
                    prefix_over_selected=round(us[old_plan]/us[plan], 9))
                for batches in (1, 10, 100, 1000):
                    baseline = costs["prefix"]+conversion[old_plan]+batches*us[old_plan]
                    estimated = index+decision+conversion[plan]+batches*us[plan]
                    rows[f"ratio_{batches}"] = round(baseline/estimated, 9)
                results.append(rows)
    assert next(incoming, None) is None and len(results) == 144*8
    save(out / "cpu.csv", raw)
    save(out / "replay.csv", results)
    summaries(out, results)
    sensitivity(out, save, read, model, panels, ROOT)
    if src is None:
        save(out / "environment.csv", [dict(python=platform.python_version(), numpy=np.__version__,
            os=platform.system(), arch=platform.machine(), repeats=REPEAT, trials=TRIALS, warmup=WARM,
            order=ORDER_SEED, sampling=selector.SEED)])
    else:
        info = read(src / "environment.csv")
        assert [int(info[0][k]) for k in ("repeats", "trials", "warmup", "order", "sampling")] == [
            REPEAT, TRIALS, WARM, ORDER_SEED, selector.SEED]
        save(out / "environment.csv", info)
    print("Conventional selection,", synth, "synthetic and 144 archived cases.", len(raw), "timing blocks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, help="Run fresh CPU timing blocks in a new folder")
    parser.add_argument("--source", type=Path, default=HERE / "results")
    a = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if a.record:
        a.record.mkdir(parents=True, exist_ok=False)
        assess(a.record)
    else:
        with TemporaryDirectory() as tmp:
            dest = Path(tmp)
            assess(dest, a.source)
            assert {p.name for p in dest.glob("*.csv")} == {p.name for p in a.source.glob("*.csv")}
            for p in dest.glob("*.csv"):
                assert p.read_bytes() == (a.source / p.name).read_bytes(), p.name
            print("Conventional evidence verified.")
