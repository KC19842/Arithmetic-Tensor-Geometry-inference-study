"""Independently verify the two full raw experiments. Requires only Python 3.10+."""
import argparse
import csv
import hashlib
import json
import math
import random
import re
import statistics
from datetime import datetime
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELS = ("modes", "conv", "mlp")
BATCHES = (1, 16, 64)
WORK = ("identical", "overlap", "semantic", "random", "adversarial")
ARMS = ("A", "B", "C", "D", "E", "D-G", "D-R", "M", "P", "LRU", "Graph", "D-cache")
RULES = dict(zip(ARMS, ("native", "tuned", "line", "line", "size", "native",
                       "line", "mac", "axes", "native", "native", "line")))
LIMITS = {"relative_l2": 1e-4, "kl_nats": 1e-6, "changed": 0}
RAW = ("run.json", "plans.json", "quality_and_memory.json", "order_scan.json", "trials.csv")
WEIGHTS = ("modes.npz", "atg_gpu/weights/conv.npz", "atg_gpu/weights/mlp.npz")
ORDERS = {"".join(p) for p in permutations("0123")}
N, ROUNDS = 16, 15


def require(ok, *where):
    if not ok:
        raise ValueError(" ".join(map(str, where)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def good(x):
    return math.isfinite(x) and x >= 0


def quality(row, size, where):
    result = {key: float(row[key]) for key in ("relative_l2", "kl_nats", "max_abs")}
    result.update({key: int(row[key]) for key in ("changed", "correct", "count")})
    require(str(row["passed"]) == "True" and result["count"] == size
            and all(good(x) for x in result.values()) and result["correct"] <= size
            and all(result[k] <= v for k, v in LIMITS.items()), where, "quality", result)
    return result


def validate_scan(records):
    require(len(records) == len(BATCHES) * 24, "scan length")
    scores = {}
    for batch in BATCHES:
        rows = {r["order"]: r for r in records if r["batch"] == batch}
        require(rows.keys() == ORDERS, batch, "order set")
        for order, r in rows.items():
            shape, tmp, macs = [4, 7, 4, 7], [], 0
            for i in map(int, order):
                shape[i], old = (5, 9, 3, 5)[i], shape[i]
                tmp.append(batch * math.prod(shape))
                macs += tmp[-1] * old
            line = sum(map(math.log2, tmp[:-1]))
            axes = sum(abs(int(i)-int(j))*math.log2(n) for i, j, n in zip(order, order[1:], tmp))
            require(macs == r["macs"] and sum(tmp[:-1]) == r["temporary_elements"]
                    and math.isclose(line, r["line"]) and math.isclose(axes, r["axes"]),
                    batch, order, "cost mismatch")
            require(len(r["samples"]) == 7 and all(good(x) and x > 0 for x in r["samples"])
                    and r["ms"] == statistics.median(r["samples"]), batch, order, "calibration")
        winner = min(rows, key=lambda o: rows[o]["ms"])
        require([o for o in rows if rows[o]["selected"]] == [winner], batch, "winner")
        scores[batch] = rows
    return scores


def validate_plan(plan, arms, rows):
    model, batch, strat = plan["model"], plan["batch"], plan["strategies"]
    require(tuple(strat) == ARMS and set(plan["paths"]) == {s["key"] for s in strat.values()},
            model, batch, "plan coverage")
    require(len({strat[a]["key"] for a in ("D", "E", "D-R", "D-cache")}) == 1,
            model, batch, "unmatched paths")
    for key, route in plan["paths"].items():
        quality(route["check"], 4*batch, (model, batch, key))
        require(not route["profile"]["unknown_flop_ops"], model, batch, key, "unknown FLOPs")
    for a, s in strat.items():
        ctx = model, batch, a
        graph = a not in ("A", "C", "LRU")
        cache = a not in ("A", "C", "Graph", "D-cache")
        arithmetic = a in ("C", "D", "D-G", "P", "D-cache")
        conventional = graph and a != "Graph"
        rule = RULES[a]
        expected = dict(rule=rule, graph=graph, cache=cache, arithmetic=arithmetic,
                        conventional=conventional)
        require(all(arms[a][k] == v for k,v in expected.items()) and s["rule"] == rule
                and s["capacity"] == (8 if cache else 0), ctx, "flags")
        gate = s["gate"]
        require((gate is None) if not arithmetic else
                (gate["applicable"] is False and gate["excluded"] is False), ctx, "gate")
        require(all(good(s[k]) for k in ("setup_ms", "selector_ms", "gate_ms", "atg_planning_ms")),
                ctx, "planning time")
        order = geo = None
        if model == "modes":
            order = "0123"
            if rule == "tuned":
                order = next(o for o in rows if rows[o]["selected"])
            elif rule != "native":
                field = {"size": "temporary_elements", "mac": "macs"}.get(rule, rule)
                order = min(sorted(rows), key=lambda o: rows[o][field])
            geo = rows[order]["axes" if rule == "axes" else "line"]
        key = (order or "fixed") + ("-fold" if conventional and model == "conv" else "")
        key += "-graph" if graph else "-eager"
        require((s["order"], s["geo"], s["key"]) == (order, geo, key)
                and plan["paths"][key]["graph"] == graph, ctx, "unexpected path")


def validate_run(folder, state, audit):
    stamp = datetime.fromisoformat
    require(stamp(state["math_validated"]) < stamp(state["started"]) < stamp(state["finished"]),
            folder.name, "math must precede measurement")
    require(state["quality"] == LIMITS and tuple(state["arms"]) == ARMS and state["warmup"] == 2
            and state["rounds"] == ROUNDS and state["requests"] == N
            and tuple(state["models"]) == MODELS and tuple(state["batches"]) == BATCHES,
            folder.name, "protocol")
    require({k.replace(chr(92), "/"): v for k,v in state["hashes"].items()}
            == {k: sha(HERE/k) for k in WEIGHTS}, folder.name, "weight hashes")
    seed = state["seed"]
    schedule = list(product(MODELS, BATCHES))
    random.Random(seed).shuffle(schedule)
    require(state["schedule"] == list(map(list, schedule)), folder.name, "block randomization")
    scan = load(folder/"order_scan.json")
    scores = validate_scan(scan)
    plans = load(folder/"plans.json")
    require([(p["model"], p["batch"]) for p in plans] == schedule, folder.name, "plans")
    checks = load(folder/"quality_and_memory.json")
    with (folder/"trials.csv").open(encoding="utf-8", newline="") as fh:
        trials = list(csv.DictReader(fh))
    cells = len(schedule)*len(WORK)
    require(len(checks) == cells*len(ARMS) and len(trials) == len(checks)*ROUNDS,
            folder.name, "record count")
    preflight, timed = iter(checks), iter(trials)
    traces, maxima = {}, dict(relative_l2=0, kl_nats=0, max_abs=0, changed=0)
    for i, ((model, batch), plan) in enumerate(zip(schedule, plans)):
        validate_plan(plan, state["arms"], scores[batch])
        rng = random.Random(seed+123*i)
        workloads = list(WORK)
        rng.shuffle(workloads)
        for work in workloads:
            order = list(ARMS)
            rng.shuffle(order)
            pre, hits = {}, {}
            for a in order:
                ctx = model, batch, work, a
                row = next(preflight)
                require((row["model"], row["batch"], row["workload"], row["arm"]) == ctx,
                        ctx, "preflight order")
                trace = traces.setdefault((batch, work), row["trace"])
                require(re.fullmatch("[a-f0-9]{64}", trace) and row["trace"] == trace,
                        ctx, "trace mismatch")
                pre[a] = quality(row, N*batch, ctx)
                s = plan["strategies"][a]
                path = plan["paths"][s["key"]]
                p, cap = path["profile"], s["capacity"]
                h = round(row["hit_rate"]*N)
                if not cap or work != "random":
                    expected = {"identical": N-1, "overlap": N//2}.get(work, 0) if cap else 0
                    require(h == expected, ctx, "unexpected cache hits")
                hits[a] = h
                payload = min(cap, N-h)*(p["input_bytes"]+p["output_bytes"])
                require(0 <= h < N and h/N == row["hit_rate"] and payload == row["cache_payload_bytes"],
                        ctx, "cache accounting")
                for label in ("operators", "flops", "read_bytes", "write_bytes", "h2d_bytes", "d2h_bytes"):
                    k = {"h2d_bytes": "input_bytes", "d2h_bytes": "output_bytes"}.get(label, label)
                    require(good(row[label]) and row[label] == p[k]*(N-h)/N, ctx, label)
                require(good(row["peak_bytes"]) and row["hardware_dram_bytes"] is None
                        and all(good(row[k]) and path[k] == row[k] for k in ("graph_live_bytes", "parameter_bytes")),
                        ctx, "memory")
            require(len({pre[a]["correct"] for a in ARMS}) == 1
                    and len({hits[a] for a in ARMS if state["arms"][a]["cache"]}) == 1,
                    ctx, "accuracy or hits differ")
            for t in range(ROUNDS):
                rng.shuffle(order)
                for pos, a in enumerate(order):
                    ctx = model, batch, work, t, pos, a
                    row = next(timed)
                    require((row["model"], int(row["batch"]), row["workload"], int(row["trial"]),
                             int(row["position"]), row["arm"]) == ctx, ctx, "trial order")
                    ms = float(row["ms"])
                    require(good(ms) and ms > 0 and int(row["hits"]) == hits[a]
                            and int(row["misses"]) == N-hits[a], ctx, "timing or cache")
                    metrics = quality(row, N*batch, ctx)
                    require(metrics == pre[a], ctx, "quality changed after warm-up")
                    for key in maxima:
                        maxima[key] = max(maxima[key], metrics[key])
    require(len(set(traces.values())) == len(BATCHES)*len(WORK), "distinct streams")
    summary = dict(seed=seed, cells=cells, paired_rounds=cells*ROUNDS, timed_streams=len(trials),
                   preflight_streams=len(checks), distinct_traces=len(traces), scanned_orders=len(scan),
                   matched_D_E_DminusR=len(plans), maxima=maxima,
                   math_preceded_run=True, math_matches_current_file=state["math_validated"]==audit["completed_utc"],
                   sha256={name: sha(folder/name) for name in RAW})
    return summary, traces


def validate(root):
    math_path = root/"math.json"
    if not math_path.exists():
        math_path = HERE/"results"/"math.json"
    audit = load(math_path)
    require(audit["passed"] == len(audit["tests"]) > 0 and all(t["passed"] for t in audit["tests"]),
            "synthetic validation")
    runs, seen, records = {}, set(), []
    for name in ("primary", "repeat"):
        state = load(root/name/"run.json")
        summary, traces = validate_run(root/name, state, audit)
        require(not seen.intersection(traces.values()), "unexpected shared traces between seeds")
        seen.update(traces.values())
        runs[name] = summary
        records.append(state)
    first, second = records
    require(first["seed"] != second["seed"], "same seed")
    for k in ("device", "driver", "precision", "torch", "cuda", "cpu_threads", "quality", "arms", "hashes"):
        require(first[k] == second[k], "different run settings", k)
    totals = {k: sum(run[k] for run in runs.values())
              for k in ("cells", "paired_rounds", "timed_streams", "preflight_streams", "scanned_orders")}
    totals["timed_requests"] = totals["timed_streams"]*N
    return dict(passed=True, runs=runs, totals=totals, arms=len(ARMS), rounds_per_cell=ROUNDS,
                targets=LIMITS, current_math_checks=audit["passed"], weight_hashes_verified=len(WEIGHTS),
                checks="Replayed seeded orders and selectors. Checked one trace digest per workload and batch, "
                       "quality, cache and profile accounting. Hashes cover raw files at verification time.",
                limits="Checks recorded data consistency only. Raw logits and inputs are not stored.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=HERE/"results")
    root = parser.parse_args().root
    try:
        report = validate(root)
    except (ValueError, KeyError, OSError, TypeError, StopIteration) as exc:
        report = dict(passed=False, error=str(exc))
    (root/"verification.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(report.get("totals", report))
    raise SystemExit(0 if report["passed"] else 1)
