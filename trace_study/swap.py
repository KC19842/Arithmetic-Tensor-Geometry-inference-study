"""A one-transposition challenge against summaries of the V6 trace."""
from collections import Counter
from decimal import Decimal as D, localcontext
from geometry import ROOT, save, rounded, reference, terminal_heights, evaluate, UNIT
from trace_inputs import np, load, NAMES, capture, walk
from cases import sha, score
from controls import second_moment, spread, height
from decisions import Curve, blend, order, blend_intervals
from all_budgets import certified, ranking


def construct(swapped):
    z = np.tile(np.arange(256, dtype=np.int32), 32)
    head = z[:256].reshape(8,32)
    head[4,1], head[7,1] = head[0,0], head[3,0]
    head[5,1:10:2] = head[1,:10:2]
    head[7,3:20:2] = head[2,:18:2]
    head[5,11:24:2] = head[3,2:16:2]
    if swapped:
        z[129], z[225] = z[225], z[129]
    a = 64+z//2
    u = (z%2)*64 + (z//2)%64
    return np.stack([a,a+128,u,u+256], axis=1)*(1+512+512**2)


def manual(changed):
    # Direct closed count. Begin with 256 lanes per warp position and 12
    # disjoint table cells per row. Replace 23 pairs of singleton labels.
    g256 = Counter({(16,8,1<<i):256*12 for i in range(8)})
    pairs = [(34,5),(132,9),(40,7)] + ([(129,1),(24,1)] if changed else [(17,1),(136,1)])
    for mask, count in pairs:
        g256[16,8,mask] += count*12
        for i in range(8):
            if mask >> i & 1:
                g256[16,8,1<<i] -= count*12
    return (Counter({(16,2,1):1024*12,(16,2,2):1024*12}), g256)


def certify(values, h, keys):
    six = [rounded(v) for v in values]
    checked = {}
    for mode, ranks, expected in (
            ("pure", certified(values,keys), ranking(six)),
            ("mixed",certified(blend_intervals(h,values),list(zip(h,keys))),ranking(blend(h,six)))):
        assert ranks == expected
        checked[mode] = ranks
    return six, checked


def study(out, ids):
    hw, profiles, _, _ = load("confirm_small", ROOT/"planning/results/confirm_small")
    f = dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))["f9"]
    data, meta, attributes, differences = [], [], [], []
    checks = []
    for swap in (0,1):
        x = construct(swap)
        assert x.shape == (8192,4) and x.dtype == np.int32 and 0 <= x.min() <= x.max() < 512**3
        z = (score(x,f,9) % (1<<26)).astype(np.int32)
        if not swap:
            a, b = x.copy(), z.copy()
            for arr in (a,b):
                arr[[129,225]] = arr[[225,129]]
            assert b[129] != b[225]
        else:
            assert np.array_equal(x,a) and np.array_equal(z,b)
        codes = ((x[:2048,None,:]//np.array([1,512,512**2])[None,:,None])%512).tolist()
        raw, curves = [], []
        for name in NAMES:
            hist, row = capture(x,9,name,profiles[9][name],hw)
            assert hist == walk(codes,9,name)
            curves.append(Curve(hist))
            raw.append(row)
            attributes.append(dict(swap=swap,**row))
        h = [round(r["hardware"]*1e6) for r in raw]
        if not swap:
            original = raw
        else:
            assert raw == original
        i, j = NAMES.index("g64"), NAMES.index("g256")
        assert h[i] == h[j]
        assert (curves[i].counts,curves[j].counts) == manual(swap)
        values = {k:[getattr(c,k) for c in curves] for k in ("base","final","chord")}
        values["spread"] = [spread(c,height(c)) for c in curves]
        values["quadratic"] = [second_moment(c) for c in curves]
        keys = [tuple(sorted(c.counts.items())) for c in curves]
        results = {k:certify(v,h,keys) for k,v in values.items()}
        assert results["base"][0] == [round(r["geometry"]*1e6) for r in raw]
        assert results["quadratic"][1] == results["final"][1]
        assert all(NAMES[order(r)[0]] == ("g64" if swap else "g256")
                   for r in results["final"][1].values())
        checks.append(([height(c) for c in curves], [results[k][0] for k in ("base","spread","chord")]))
        left, right = values["final"][j], values["final"][i]
        delta = (left[0]-right[1], left[1]-right[0])
        if not swap:
            assert delta[1] < 0
        else:
            assert delta[0] > 0
        with localcontext() as ctx:
            ctx.prec = 75
            brute = sum(s*n*reference(t)[0][1] for c,s in ((curves[j],1),(curves[i],-1))
                        for t,n in c.counts.items())
            assert D(delta[0])/UNIT <= brute <= D(delta[1])/UNIT
            differences.append(dict(swap=swap, delta_lo=str(D(delta[0])/UNIT),
                                    delta_hi=str(D(delta[1])/UNIT), reference=str(brute)))
        meta.append(dict(swap=swap, input_sha=sha(x), table_sha=sha(f), output_sha=sha(z),
                         row129=int(z[129]), row225=int(z[225]), distinct_scores=len(np.unique(z))))
        for k,c in enumerate(curves):
            txt = " ".join(f"{t}x{n}" for t,n in sorted((ids[t],n) for t,n in c.counts.items()))
            data.append(dict(swap=swap, plan=NAMES[k], labels=c.n, H16=height(c), hardware=h[k],
                **{label:r[0][k] for label,r in results.items()},
                **{label+"_"+method:r[1][method][k]+1
                   for label,r in results.items() for method in ("pure","mixed")}, type_counts=txt))
    assert checks[0] == checks[1]
    save(out/"swap.csv",data)
    save(out/"swap_inputs.csv",meta)
    save(out/"swap_differences.csv",differences)
    save(out/"swap_features.csv",attributes)
    return dict(plans=len(data), rows=[129,225], feature_changes=0,
                joint_g256_minus_g64=differences, outputs=meta)


def interior(out):
    rows = []
    for mask in (11,13):
        t = (4,8,mask)
        y = terminal_heights(8,mask)
        original, joint, chord, w, m = evaluate(t)
        rows.append(dict(mask=mask, y16=" ".join(map(str,y)), H16=y[-1]-y[0],
                         **{name:rounded(value) for name,value in (
                             ("base",original), ("m",m), ("joint",joint),
                             ("spread",spread(Curve({t:1}),y[-1]-y[0])),
                             ("quadratic",second_moment(Curve({t:1}))), ("chord",chord))}))
    assert all(rows[0][k] == rows[1][k] for k in ("base","spread","quadratic","H16"))
    assert rows[0]["joint"] > rows[1]["joint"]
    save(out/"interior.csv",rows)
    return rows
