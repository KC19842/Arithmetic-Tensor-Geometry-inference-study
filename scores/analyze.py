"""Recompute paired replay medians, interval estimates and the chart without torch."""
import argparse
import csv
import hashlib
import itertools
from collections import defaultdict
import numpy as np
from task import HERE, Path, WIDTHS, SEEDS, inputs, score, save_csv

KINDS = ("pairs", "repeat256", "uniform")
SIZES = (4096, 65536, 262144)
MODES = {"full26":26, "full2":2, "full1":1, "parity1":1}
PACKING = {"full26":26, "packed26":26}
REPEAT = (671,782)
TRIALS = 21


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def sha(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def check_outputs(src, model, modes=MODES, seeds=SEEDS):
    checks = read(src/"checks.csv")
    by_key = {(int(c["seed"]),int(c["h"]),int(c["n"]),c["kind"],c["mode"]):c for c in checks}
    assert len(by_key) == len(checks) == 54*len(modes)
    for key in itertools.product(seeds, WIDTHS, SIZES, KINDS):
        seed,h,n,kind = key
        x = inputs(model,h,seed,kind,n)
        z = score(x,model[f"f{h}"],h)
        for mode,q in modes.items():
            item = by_key[key+(mode,)]
            assert sha(x) == item["input_sha"]
            assert sha((z % (1<<q)).astype(np.int32)) == item["output_sha"]


def summarize(src, out, modes=MODES, seeds=SEEDS):
    out.mkdir(exist_ok=True, parents=True)
    raw = read(src/"gpu.csv")
    assert len(raw) == 54*len(modes)*TRIALS
    data, orders = defaultdict(dict), defaultdict(list)
    for row in raw:
        key = (int(row["h"]), int(row["n"]), row["kind"], int(row["seed"]), int(row["trial"]))
        orders[key].append(int(row["pos"]))
        data[key][row["mode"]] = float(row["us"])
    assert all(sorted(values)==list(range(len(modes))) for values in orders.values())
    rng = np.random.default_rng(508)
    rows = []
    for h,n,kind in itertools.product(WIDTHS, SIZES, KINDS):
        a = np.array([[[data[h,n,kind,s,t][m] for m in modes]
                       for t in range(TRIALS)] for s in seeds])
        assert np.isfinite(a).all() and np.all(a > 0)
        # Resample entire paired blocks within each fixed stream seed.
        idx = rng.integers(TRIALS, size=(4000,len(seeds),TRIALS))
        draws = a[np.arange(len(seeds))[None,:,None], idx]
        def ci(sample):
            return np.quantile(np.median(sample, axis=(1,2)), [.025,.975])
        entry = dict(h=h,n=n,kind=kind)
        for i, mode in enumerate(modes):
            med = np.median(a[:,:,i])
            lo,hi = ci(draws[:,:,:,i])
            for suffix, val in (("us",med),("lo",lo),("hi",hi),("Mqps",n/med)):
                entry[f"{mode}_{suffix}"] = f"{val:.6f}"
        ratio = np.median(a[:,:,-2]/a[:,:,-1])
        lo,hi = ci(draws[:,:,:,-2]/draws[:,:,:,-1])
        entry["packing_ratio" if modes == PACKING else "parity_ratio"] = f"{ratio:.6f}"
        rows.append(dict(**entry, ratio_lo=f"{lo:.6f}",
                         ratio_hi=f"{hi:.6f}"))
    save_csv(out/"timing.csv", rows)
    return rows


def chart(src, out, timing):
    panel = read(src/"panel.csv")
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 496" width="1040" height="496">',
           '<rect width="1040" height="496" fill="#fafbfc"/>',
           '<style>text{font-family:Arial,sans-serif;fill:#182f43;font-size:15px}.title{font-size:21px;font-weight:bold}.note{font-size:14px;fill:#486074}</style>']
    def label(x,y,t,cl="",anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" class="{cl}" text-anchor="{anchor}">{t}</text>')
    def line(x,y,u,v,color="#d9e2ea",w=1):
        svg.append(f'<path d="M{x},{y} L{u},{v}" stroke="{color}" stroke-width="{w}"/>')
    def box(x,y,u,v,c):
        svg.append(f'<rect x="{x}" y="{y}" width="{u}" height="{v}" rx="3" fill="{c}"/>')
    label(32,42,"Which total widths can be ruled out?", "title")
    label(32,71,"Full code space, exact 26-bit score. Each cell tests K / d.", "note")
    colors = {"rank":"#425f81", "square":"#007c73", "open":"#dce4eb"}
    for i,h in enumerate(WIDTHS):
        y = 145+i*66
        label(33,y+28,str(3*h)+" bits")
        selected = [a for a in panel if int(a["h"])==h and a["q"]=="26" and a["budget2"]=="0"]
        for j,item in enumerate(selected):
            x = 97+47*j
            box(x,y,42,46,colors[item["decision"]])
            if i == 0:
                label(x+21,y-15,f'{float(item["K_over_d"]):g}',anchor="middle")
    for x, key, name in [(32,"rank","Rank"),(138,"square","Additional square exclusions"),(412,"open","Open")]:
        box(x,357,15,15,colors[key])
        label(x+22,370,name)
    label(32,425,"The extra exclusions disappear on the observed catalogs.", "note")
    label(32,450,"Width counts mathematical channels.", "note")
    line(540,25,540,462)
    label(567,42,"How long does the native score take?", "title")
    label(567,71,"26-bit score, held-out pairs. Median GPU time in µs.", "note")
    subset = [a for a in timing if a["kind"]=="pairs"]
    mx = max(float(a["full26_hi"]) for a in subset)
    step = max(1,int(np.ceil(mx/4)))
    X = lambda j: 645+153*j
    Y = lambda t: 321-209*t/(4*step)
    for j in range(5):
        y = Y(j*step)
        line(617,y,992,y)
        label(608,y+5,j*step,anchor="end")
    for j,n in enumerate(SIZES):
        label(X(j),346,f"{n:,}",anchor="middle")
    for i,h in enumerate(WIDTHS):
        c = ["#007c73","#c55326","#425f81"][i]
        x = 618+130*i
        box(x,371,15,15,c)
        label(x+22,384,str(3*h)+" bits")
        prev = None
        for j,n in enumerate(SIZES):
            item = next(a for a in subset if a["h"]==h and a["n"]==n)
            x = X(j)+10*(i-1)
            y,lo,hi = [Y(float(item["full26_"+s])) for s in ("us","lo","hi")]
            if prev:
                line(*prev,x,y,c,2)
            line(x,lo,x,hi,c,2)
            line(x-4,lo,x+4,lo,c)
            line(x-4,hi,x+4,hi,c)
            svg.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{c}"/>')
            prev = (x,y)
    label(567,425,"Queries per replay. Bars show 95% bootstrap intervals.", "note")
    label(567,450,"All timings use the same direct CUDA algorithm.", "note")
    (out/"overview.svg").write_text("\n".join(svg+["</svg>",""]),encoding="utf8",newline="\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--src", type=Path, default=HERE/"results")
    p.add_argument("--out", type=Path, default=HERE/"rerun")
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    chart(a.src, a.out, summarize(a.src, a.out))
    summarize(a.src/"packing", a.out/"packing", PACKING)
    summarize(a.src/"repeat", a.out/"repeat", PACKING, REPEAT)
