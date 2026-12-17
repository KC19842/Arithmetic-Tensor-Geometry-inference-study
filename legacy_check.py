"""CPU-only replay of legacy matrix choices from the archived v1 tuning traces."""
import argparse, csv, hashlib, json
from dataclasses import replace
from pathlib import Path
from statistics import geometric_mean
from atg_gpu import optimizer as opt

ROOT = Path(__file__).resolve().parent / "results"
INPUT = ROOT / "legacy_inputs.csv"


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)


def extract(folder):
    rows = []
    for name in ("fp32","repeat1730","repeat1731","fp16"):
        raw = (folder/name/"results.json").read_bytes()
        report = json.loads(raw)
        for c in report["cases"]:
            obs = {k:{a:v[a] for a in ("ms","samples") if a in v}
                   for k,v in c["matched_trials"].items()}
            held = {v["plan"]:v["ms"] for v in c["methods"].values() if v["plan"].startswith("(")}
            rows.append(dict(run=name,sha256=hashlib.sha256(raw).hexdigest(),dtype=report["dtype"],
                seed=c["seed"],budget=report["budget"],case=c["name"],dims=json.dumps(c["dims"]),
                batch=c["batch"],guided=" ".join(c["tuned_candidates"]),
                control=" ".join(c["control_candidates"]),static=c["methods"]["geometry"]["plan"],
                paired=c["methods"]["paired_geo"]["plan"],observations=json.dumps(obs),
                heldout_ms=json.dumps(held)))
    write(INPUT,rows)


def check(r):
    item = {"float16":2,"float32":4}[r["dtype"]]
    opts = [p for p in opt.plans(json.loads(r["dims"]),int(r["batch"]))
            if p.temp_elements*item <= 256*2**20]
    # Replace precisely one score. All tie breaks, backfill and MAC rules are identical.
    volume = [replace(p,wire_cost=p.temp_elements) for p in opts]
    budget = int(r["budget"])
    g,v = (opt.shortlist(ps,budget,True) for ps in (opts,volume))
    def names(plans):
        return " ".join(p.expr for p in plans)
    assert names(g)==r["guided"] and names(opt.shortlist(opts,budget,False))==r["control"]
    assert opt.geometry_pick(opts).expr==r["static"]
    vs = opt.geometry_pick(volume).expr
    obs,held = json.loads(r["observations"]),json.loads(r["heldout_ms"])
    gep = opt.choose(g,obs).expr
    assert gep==r["paired"]
    vol = opt.choose(v,obs).expr if all(p.expr in obs for p in v) else None
    ratio = held[vol]/held[gep] if vol in held else None
    return dict(run=r["run"],case=r["case"],wire_static=r["static"],volume_static=vs,
                same_static=int(vs==r["static"]),wire_list=names(g),volume_list=names(v),
                same_list=int(names(g)==names(v)),wire_winner=gep,volume_winner=vol,
                same_winner=int(gep==vol) if vol else None,heldout_volume_over_wire=ratio)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extract",type=Path,help="Optional original measured folder")
    args=ap.parse_args()
    if args.extract:
        extract(args.extract)
    with INPUT.open(encoding="utf-8") as f:
        rows=[check(r) for r in csv.DictReader(f)]
    write(ROOT/"legacy_check.csv",rows)
    for run in dict.fromkeys(r["run"] for r in rows):
        block=[r for r in rows if r["run"]==run]
        ratios=[r["heldout_volume_over_wire"] for r in block if r["heldout_volume_over_wire"]]
        print(run,len(block),"same static/list/winner",
              [sum(r[k] or 0 for r in block) for k in ("same_static","same_list","same_winner")],
              "missing tuning",sum(r["volume_winner"] is None for r in block),
              "covered ratios",len(ratios), geometric_mean(ratios) if ratios else None)
