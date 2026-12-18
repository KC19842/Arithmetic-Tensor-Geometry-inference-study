"""Recompute every V6 candidate. The live arithmetic column is a counterfactual replay."""
from itertools import combinations
from unittest.mock import patch
import sys
import numpy as np
from io_utils import ROOT, save, summary

sys.path.insert(0, str(ROOT / "planning"))
import live
import policy
import prices
from evidence import load, checked, read, definitions


def compare(a, b):
    return int(a > b) - int(a < b)


def normalized(rows, col):
    v = np.array([r[col] for r in rows], dtype=np.float64)
    assert np.isfinite(v).all() and min(v) > 0
    return v / np.median(v)


def replay(out):
    src = ROOT / "planning/results"
    model = dict(np.load(ROOT / "scores/results/model.npz", allow_pickle=False))
    names = policy.NAMES
    records, pairs, totals = [], [], []
    for panel in ("pilot", "expanded", "confirm_small", "confirm_large", "live"):
        path = src / panel
        saved = panel != "live"
        if saved:
            jobs = definitions(panel)
            hw, resources, captures, _ = load(panel, path)
            original = {(int(r["case"]), r["plan"]): r for r in read(path / "features.csv")}
            rankings = {(int(r["case"]), r["rule"]): (r.get("order") or r["ranking"]).split()
                        for r in read(path / "selection.csv")}
            assert len(original) == len(jobs) * len(names)
        else:
            jobs = live.jobs()
            hw, resources, _ = live.profile(src)
            captures = {(int(r["case"]), r["plan"]): r for r in read(path / "checks.csv")}
            actual = read(path / "calibration.csv")
        assert len(captures) == len(jobs) * (1 + len(names))
        start = len(pairs)
        for k, (h, n, kind, seed) in enumerate(jobs):
            x = checked(model, jobs, captures, k, ["byte"] + names)
            raw = []

            def capture(w, spread):
                a = prices.exact_price(w, spread)
                raw.append((w, a))
                return a

            # Read w where it is passed into exact_price, before either score is rounded.
            with patch.object(policy, "exact_price", side_effect=capture):
                rows = policy.trace(x, h, resources[h], hw)
            assert len(raw) == len(names) and [r["plan"] for r in rows] == names
            orders = policy.proposals(rows, seed)
            g, a, t = (normalized(rows, col) for col in ("geometry", "arithmetic", "hardware"))
            mixed = t + a
            assert orders["combined"] == [names[i] for i in np.argsort(mixed, kind="stable")]
            if saved:
                for col in ("geometry", "arithmetic", "combined"):
                    assert rankings[k, col] == orders[col]
            else:
                for col in ("geometry", "combined"):
                    observed = [r["plan"] for r in actual if int(r["case"]) == k and r["method"] == col]
                    assert sorted(observed) == sorted(orders[col][:3])
            for i, (r, (w, v)) in enumerate(zip(rows, raw, strict=True)):
                label = names[i]
                if saved:
                    old = original[k, label]
                    for col in ("geometry", "arithmetic", "hardware", "cut"):
                        assert float(old[col]) == r[col], (panel, k, label, col)
                assert w.hex() == v.hex() and v == w and a[i] == g[i] and t[i] + g[i] == mixed[i]
                assert r["geometry"] == r["arithmetic"] == round(w, 6)
                records.append(dict(panel=panel, case=k, h=h, n=n, kind=kind, seed=seed, plan=label,
                    source="recorded" if saved else "reconstructed", raw_w=w, raw_a=v,
                    geometry=r["geometry"], arithmetic=r["arithmetic"],
                    norm_g=repr(float(g[i])), norm_a=repr(float(a[i])),
                    rank_g=orders["geometry"].index(label)+1, rank_a=orders["arithmetic"].index(label)+1,
                    midrank=1+int((g < g[i]).sum())+(int((g == g[i]).sum())-1)/2,
                    mixed_g=repr(float(t[i]+g[i])), mixed_a=repr(float(mixed[i])),
                    mixed_rank=orders["combined"].index(label)+1))
            for i, j in combinations(range(len(names)), 2):
                pair = dict(panel=panel, case=k, left=names[i], right=names[j])
                for col, u, v in (("raw", raw[i], raw[j]),
                                  ("saved", (rows[i]["geometry"], rows[i]["arithmetic"]),
                                            (rows[j]["geometry"], rows[j]["arithmetic"])),
                                  ("norm", (g[i], a[i]), (g[j], a[j])),
                                  ("mixed", (t[i]+g[i], mixed[i]), (t[j]+g[j], mixed[j]))):
                    pair[col+"_g"] = compare(u[0], v[0])
                    pair[col+"_a"] = compare(u[1], v[1])
                    assert pair[col+"_g"] == pair[col+"_a"]
                pairs.append(pair)
        p = pairs[start:]
        totals.append(dict(panel=panel, cases=len(jobs), candidates=len(jobs)*len(names), pairs=len(p),
                           raw_ties=sum(r["raw_g"] == 0 for r in p),
                           rounded_ties=sum(r["saved_g"] == 0 for r in p),
                           rounding_changes=sum(r["raw_g"] != r["saved_g"] for r in p),
                           normalization_changes=sum(r["saved_g"] != r["norm_g"] for r in p),
                           mixed_ties=sum(r["mixed_g"] == 0 for r in p),
                           disagreements=sum(any(r[c+"_g"] != r[c+"_a"]
                                                 for c in ("raw", "saved", "norm", "mixed")) for r in p)))
    assert len(records) == 1700 and len(pairs) == 7650
    save(out / "v6_candidates.csv", records)
    save(out / "v6_pairs.csv", pairs)
    save(out / "v6_panels.csv", totals)
    result = {k: sum(r[k] for r in totals) for k in totals[0] if k != "panel"}
    summary(out / "v6_replay.json", result)
    return result
