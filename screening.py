"""Fixed-point two-bank screening experiment. CPU only, standard library."""
import argparse
import csv
import hashlib
import json
import math
import platform
import random
from decimal import Decimal as D, localcontext
from itertools import product
from pathlib import Path
from statistics import median
from time import perf_counter_ns

from arithmetic import rectangle, two_error

HERE = Path(__file__).resolve().parent
SEED = 96631
GUARD = 1e-10


def widths(d):
    return dict(unit=(1, 1), asymmetric=(d, 1), quarter=(d//4, d//4),
                half=(d//2, d//2), balanced=(d, d), unequal=(2*d, d//2),
                double=(2*d, 2*d), split=(d*d//2, d*d//2), full=(d*d, 1))


def generate(start):
    budgets = [(0, 8, 0.)] + [(b, q, e) for (b, q), e in product(
        [(0, 8), (1, 7), (4, 4), (1, 31)], [1/128, 1/32, 1/8, 1/2])]
    for n in range(start, start+32, 4):
        for label, (m, v) in widths(1 << n).items():
            for b, q, e in budgets:
                yield label, (n, m, v, b, q, e)


def rank_cap(d, m, v):
    """Smallest normalized restricted rank cap across both orientations."""
    if m < v:
        m, v = v, m
    # For m >= v and r >= 1, m/r + vr <= v/r + mr.
    k = min(d, max(1, math.isqrt(m//v)))
    return min(1., (m + v*k*k)/(k*d), (m + v*(k+1)**2)/((k+1)*d) if k < d else 1.)


def rank_tests(n, m, v, b, q, e):
    cap = rank_cap(1 << n, m, v)
    det = (1-e*e) * (q - math.log2(1+e)) / (q+b)
    support = max(0., 1-(e*2**b)**2)
    return cap, det, support


def baseline(case):
    cap, det, support = rank_tests(*case)
    return max(det, support) > cap + GUARD


def gate(case, cache=None):
    n, m, v, b, q, e = case
    key = (n, m, v)
    if cache is None:
        gap = rectangle(*key)['normalized_gap']
    else:
        if key not in cache:
            cache[key] = rectangle(*key)['normalized_gap']
        gap = cache[key]
    return two_error(gap, e, b, q)['excluded']


def verify_margin(case, gap):
    """Independent 55-digit evaluation of the midpoint gap and two-error margin."""
    n, m, v, b, q, e = case
    with localcontext() as ctx:
        ctx.prec = 55
        log2 = D(2).ln()
        a, z = (D(w).ln()/(2*n*log2) for w in (m, v))
        g = D(0)
        if a*a + z*z < 1:
            s = (1-a*a).sqrt()
            t = (1-z*z).sqrt()
            c = ((1+a*t+s*z)/2).sqrt()
            delta = 2*(1+s*t+a*z).sqrt()
            g = max(g, 4*n*(1-c)/delta - 1)
        if abs(g-D(gap)) > D('1e-12'):
            raise AssertionError('Geometric constructions disagree')
        alpha = (1+3*D(e)).ln()/log2
        beta = D(b)/(b+q)
        theta = 1-alpha-beta
        if theta <= D('1e-12'):
            return False
        loss = -sum(p*p.ln()/log2 for p in (theta, alpha, beta) if p)
        return theta*g-loss > D('1e-10')


def decisions():
    for panel, start in [('reference', 4), ('reserved', 6)]:
        for name, case in generate(start):
            n, m, v, b, q, e = case
            cap, det, support = rank_tests(*case)
            gap = rectangle(n, m, v)['normalized_gap']
            out = two_error(gap, e, b, q)
            extra, base = out['excluded'], baseline(case)
            if verify_margin(case, gap) != extra:
                raise AssertionError('Arithmetic decisions disagree')
            if name in ('split', 'full') and (base or extra):
                raise AssertionError('A known feasible control was excluded')
            yield dict(panel=panel, widths=name, bits=n, m=m, v=v, b=b, q=q, epsilon=e,
                       rank_cap=cap, determinant_floor=det, support_floor=support,
                       gap=gap, theta=out['theta'], margin=out['margin'],
                       determinant=int(det > cap+GUARD), support=int(support > cap+GUARD),
                       baseline=int(base), atg=int(extra), joint=int(base or extra),
                       added=int(extra and not base))


def checks():
    for d in (2, 4, 8, 16, 32):
        for m, v in product(range(1, 33), repeat=2):
            brute = min(1., min((a+c*r*r)/(r*d) for a,c in [(m,v), (v,m)] for r in range(1,d+1)))
            if rank_cap(d, m, v) != brute:
                raise AssertionError('Incorrect rank minimization')
    # Explicit positive controls. Each matched query-address tuple needs
    # one rank-one term in either partition. Assign the first m to bank A.
    examples = 0
    for n in (1, 2):
        d = 1 << n
        for b, q, dropped in [(0, 8, 0), (1, 7, 1), (4, 4, d*d//4)]:
            pairs = list(product(range(d), repeat=2))[:d*d-dropped]
            m = len(pairs)//2
            err = 0
            for i,j,k,l in product(range(d), repeat=4):
                A = sum((i==a and j==c)*(k==a and l==c) for a,c in pairs[:m])
                B = sum((i==a and l==c)*(j==c and k==a) for a,c in pairs[m:])
                raw = (A+B)*(1+(1<<q))*(1<<b)
                decoded = (raw % (1<<(q+b)))/(1<<b)
                err += (int(i==k and j==l)-decoded)**2
            case = n, m, len(pairs)-m, b, q, math.sqrt(err)/d
            if err != dropped or baseline(case) or gate(case):
                raise AssertionError('Failed explicit example')
            examples += 1
    return dict(rank_comparisons=5*32*32, explicit_examples=examples)


def run_filter(order, method):
    if method == 'base':
        return [baseline(case) for case in order]
    cache = {} if method == 'cached' else None
    return [baseline(case) or gate(case, cache) for case in order]


def timing():
    seq = random.Random(SEED)
    panel = [c for _, c in generate(6)]
    expected = {case: (baseline(case), baseline(case) or gate(case)) for case in panel}
    arms = ['base', 'joint', 'cached']
    for trial in range(-3, 25):
        seq.shuffle(panel)
        seq.shuffle(arms)
        for position, method in enumerate(arms):
            start = perf_counter_ns()
            flags = run_filter(panel, method)
            elapsed = perf_counter_ns()-start
            if flags != [expected[c][int(method!='base')] for c in panel]:
                raise AssertionError('Decision mismatch during timing')
            yield dict(round=trial, warmup=int(trial<0), position=position,
                       method=method, cases=len(panel), excluded=sum(flags), elapsed_ns=elapsed)


def summarize(rows, timings):
    counts = []
    for panel, exact in product(('reference', 'reserved'), (True, False)):
        subset = [r for r in rows if r['panel']==panel and (r['epsilon']==0)==exact]
        fields = 'determinant support baseline atg joint added'.split()
        counts.append(dict(panel=panel, exact=exact, cases=len(subset),
                           **{k:sum(r[k] for r in subset) for k in fields}))
    saved = sum(c['added'] for c in counts if c['panel']=='reserved')
    n = timings[0]['cases']
    rng = random.Random(SEED+1)
    index = [rng.choices(range(25), k=25) for _ in range(4000)]
    def stats(values):
        draws = sorted(median(values[i] for i in sample) for sample in index)
        return [round(x, 5) for x in (median(values), draws[99], draws[3899])]
    perf = {}
    for arm in ['base','joint','cached']:
        times = [r['elapsed_ns']/1000 for r in timings if r['method']==arm and not r['warmup']]
        perf[arm] = dict(us_per_case=stats([t/n for t in times]))
        if arm == 'base':
            reference = times
        elif saved:
            perf[arm]['us_per_added'] = stats([(t-u)/saved for t,u in zip(times, reference)])
    return dict(exclusions=counts, time_median_lo_hi=perf)


def save(folder, filename, rows):
    with (folder/filename).open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=HERE/'results'/'screening')
    dst = p.parse_args().out
    dst.mkdir(exist_ok=True, parents=True)
    validated = checks()
    rows = list(decisions())
    samples = list(timing())
    info = dict(**summarize(rows, samples), **validated, seed=SEED,
                python=platform.python_version(), system=platform.system(),
                protocol_sha256=hashlib.sha256((HERE/'SCREEN_PROTOCOL.md').read_bytes()).hexdigest())
    save(dst,'decisions.csv',rows)
    save(dst,'timings.csv',samples)
    (dst/'summary.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print(json.dumps(info, indent=2))
