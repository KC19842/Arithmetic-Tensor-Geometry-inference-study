"""Reconstruct V6 label placements twice. Read archived metadata, never call a device."""
from collections import Counter
from unittest.mock import patch
import sys
from geometry import ROOT, COPY, save, rounded

sys.path.insert(0, str(ROOT / "planning"))
import policy
import live
import numpy as np
from cases import MENU, NAMES, definitions, read
from evidence import checked, load


def capture(x, h, name, profile, hw):
    hist = Counter()
    inner = policy.width

    def observe(keys, positions, active, delta):
        n = keys.shape[2]//32
        assert n in (2, 4, 8) and delta in (1., .25)
        ids = keys[active]
        result = inner(keys, positions, active, delta)
        if len(ids):
            lane = ((positions[active]+.5)*n-.5)
            warp = lane.astype(np.int32)
            assert np.array_equal(lane, warp) and 0 <= warp.min() <= warp.max() < n
            index = ids.argsort(kind="stable")
            first = np.r_[0, 1+np.flatnonzero(np.diff(ids[index]))]
            masks = np.bitwise_or.reduceat((1 << warp)[index], first)
            assert len(masks) == result[1]
            for m, count in enumerate(np.bincount(masks)):
                if count:
                    hist[int(delta*16), n, m] += int(count)
        return result

    with patch.object(policy, "width", observe):
        f = policy.estimate(x[:policy.SAMPLE], h, name, dict(profile, batch=len(x)), hw)
    if f["fill_sectors"]:
        hist[COPY] = int(f["fill_sectors"]*64)
    return hist, f


def walk(codes, h, plan):
    """Loop directly over CTA, step, query and digit. No calls to V6 price or trace code."""
    _, block, steps, staged_rows = next(job for job in MENU if job[0] == plan)
    d = 1 << h
    hist = Counter()
    for first in range(0, len(codes), block*steps):
        if staged_rows:
            hist[COPY] += 3*d*staged_rows
        for step in range(steps):
            requests = {}
            for lane in range(block):
                base, inc = (first+lane*steps, 1) if plan.endswith("near") else (first+lane, block)
                i = base+step*inc
                if step and plan.startswith("memo") and codes[i] == codes[base]:
                    continue
                bit = 1 << (lane//32)
                for digit, (a, b, u, v) in enumerate(codes[i]):
                    for row, col in ((a, u), (b, v), (a, v), (b, u)):
                        key = digit, row, col
                        requests[key] = requests.get(key, 0) | bit
            hist.update((4 if row < staged_rows else 16, block//32, mask)
                        for (_, row, _), mask in requests.items())
    return hist


def collect(out, ids):
    src = ROOT / "planning/results"
    model = dict(np.load(ROOT/"scores/results/model.npz", allow_pickle=False))
    saved = read(ROOT/"separability/results/v6_candidates.csv")
    old = {(r["panel"], int(r["case"]), r["plan"]): r for r in saved}
    assert len(old) == 1700
    raw, cases = [], []
    for panel in ("pilot", "expanded", "confirm_small", "confirm_large", "live"):
        where = src/panel
        if panel == "live":
            jobs = live.jobs()
            hw, resources, _ = live.profile(src)
            hashes = {(int(r["case"]), r["plan"]): r for r in read(where/"checks.csv")}
        else:
            jobs = definitions(panel)
            hw, resources, hashes, _ = load(panel, where)
        for k, (h, n, kind, seed) in enumerate(jobs):
            x = checked(model, jobs, hashes, k, ["byte"]+NAMES)
            # A standalone base-d expansion for the scalar cross-check.
            powers = np.array([1, 1 << h, 1 << (2*h)], dtype=np.int64)
            codes = ((x[:2048, None, :]//powers[None, :, None]) % (1 << h)).tolist()
            case = dict(panel=panel, case=k, h=h, n=n, kind=kind, seed=seed)
            plans = []
            for name in NAMES:
                hist, row = capture(x, h, name, resources[h][name], hw)
                assert hist == walk(codes, h, name), (panel, k, name)
                recorded = old[panel, k, name]
                assert row["geometry"] == row["arithmetic"] == float(recorded["geometry"])
                cells = " ".join(f"{key}x{v}" for key, v in sorted((ids[t], v) for t, v in hist.items()))
                raw.append(dict(**case, plan=name, hardware=row["hardware"], labels=sum(hist.values()),
                                base=row["geometry"], type_counts=cells))
                plans.append(dict(name=name, counts=hist, geometry=round(row["geometry"]*1e6),
                                  hardware=round(row["hardware"]*1e6), g_rank=int(recorded["rank_g"]),
                                  h_rank=int(recorded["mixed_rank"])))
            cases.append((case, plans))
        print("Cross-checked both label counts in", panel, len(jobs)*10, "plans", flush=True)
    assert len(raw) == 1700
    save(out/"histograms.csv", raw)
    return cases
