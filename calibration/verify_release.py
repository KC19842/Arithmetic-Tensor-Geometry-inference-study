"""CPU-only replay of the archived decisions, calibration schedules and statistics."""
import hashlib
import json
import math
import random
import shutil
import tempfile
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from pathlib import Path

import analyze_gpu as ag
import validate_math as vm
import verify_witnesses as vw
from bounds import Proposal, proposals, widths, reject
from certificates import witness
from plan import plan

HERE = Path(__file__).resolve().parent
RESULTS = HERE / 'results'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def replay_shapes(folder):
    raw = ag.read(folder, 'trials.csv')
    state = json.loads((folder / 'run.json').read_text(encoding='utf8'))
    assert sha(HERE / 'shape_search.py') == state['source_sha256']
    assert state['seeds'] == [18337,41047] and state['rounds'] == 21 and state['warmup'] == 3
    index = {(int(t['seed']), int(t['n']), t['panel'], int(t['hot']),
              int(t['trial']), t['method']): t for t in raw}
    assert len(index) == len(raw) == 2304
    observed = ag.read(folder, 'comparisons.csv')
    reports = {(int(r['seed']),int(r['n']),r['panel'],int(r['hot']),r['contrast']): r
               for r in observed}
    assert len(observed) == len(reports) == 72
    bootstrap = random.Random(56237)
    methods = ['rank','previous','early','late']
    for seed in state['seeds']:
        rng = random.Random(seed+888)
        sizes = [19,21]
        rng.shuffle(sizes)
        for n in sizes:
            d = 1 << n
            order = [j*d//4 for j in range(2,13)]
            for panel in rng.sample(['tight','loose','shared'],3):
                items = proposals(n,panel)
                # Independent check with exact outward bounds per proposal.
                base = widths(items,'F')
                retained = {p.m+p.v for p in items if not reject(p,'F') and witness(p) is None}
                report = plan(n,1,7,max(p.eps for p in items),base)
                assert set(report['unresolved']) == retained
                boundary = max(base-retained, default=0)
                if boundary:
                    half = (boundary+1)//2
                    assert witness(Proposal(n,half,half,1,7,max(p.eps for p in items)))
                assert retained == {k for k in base if k>boundary} == widths(items,'S')
                keep = dict(rank=widths(items,'R'),previous=base,early=retained,late=retained)
                for trial in range(-3,21):
                    rng.shuffle(order)
                    for hit in rng.sample([0,1],2):
                        for pos,method in enumerate(rng.sample(methods,4)):
                            r = index[seed,n,panel,hit,trial,method]
                            assert int(r['position']) == pos
                            assert json.loads(r['keys']) == sorted(keep[method])
                            jobs = base if method=='late' else keep[method]
                            assert json.loads(r['launched']) == ([] if hit else [k for k in order if k in jobs])
                            assert int(r['cutoff']) == (boundary if method in ('early','late') else 0)
                            assert 0 < float(r['ms']) < math.inf
                            assert (float(r['device_ms'])==0 if hit else 0<float(r['device_ms'])<math.inf)
                for hit in [0,1]:
                    indices = [bootstrap.choices(range(21),k=21) for _ in range(4000)]
                    series = {m:[float(index[seed,n,panel,hit,t,m]['ms']) for t in range(21)]
                              for m in methods}
                    for ref in ['rank','previous','late']:
                        r = reports.pop((seed,n,panel,hit,ref+'/early'))
                        a,b = series[ref],series['early']
                        estimates = ag.stats([x/y for x,y in zip(a,b)],indices)
                        assert estimates == tuple(float(r[k]) for k in ('ratio','lo','hi'))
                        assert ag.st.median(a)==float(r['reference_ms'])
                        assert ag.st.median(b)==float(r['early_ms'])
    assert not reports
    print('All 2304 shape search rows and 72 paired estimates reproduced.')


def run():
    if not __debug__:
        raise RuntimeError('Please run without -O.')
    # Odd widths, duplicates, exact small feasible case, and no parity guarantee.
    probe = plan(21,1,7,Fraction(1,1024),[2097151,2097151,4194304])
    assert probe['excluded']==[2097151] and probe['unresolved']==[4194304]
    assert not plan(1,0,1,Fraction(0),[2])['excluded']
    try:
        plan(21,1,0,Fraction(0),[2097152])
    except ValueError:
        pass
    else:
        raise AssertionError('q=0 must be rejected')
    manifest = HERE / 'SHA256SUMS.txt'
    if manifest.exists():
        for line in manifest.read_text(encoding='utf8').splitlines():
            digest, name = line.split('  ',1)
            assert sha(HERE/name) == digest, name
        print('Archive checksums passed.')
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)/'results'
        shutil.copytree(RESULTS,out)
        vm.ROOT = vw.ROOT = out
        with redirect_stdout(StringIO()):
            vm.run()
            vw.main()
        # Tiny differences in libm margin values are harmless if decisions agree.
        for old,new in zip(ag.read(RESULTS,'screen.csv'), ag.read(out,'screen.csv'),strict=True):
            assert math.isclose(float(old.pop('margin')), float(new.pop('margin')), abs_tol=1e-12,rel_tol=1e-12)
            assert old==new
        for name in ['math.json','certificates.json','certificates.csv','gpu_ablations.csv']:
            assert (out/name).read_text()==(RESULTS/name).read_text(), name
        print('30960 mathematical decisions and 8124 integer witnesses reproduced.')
        for name in ('gpu','fast','verified'):
            ag.verify(out/name)
            for report in ('summary.csv','comparisons.csv','verification.json'):
                assert (out/name/report).read_text()==(RESULTS/name/report).read_text(), (name,report)
        replay_shapes(out/'shapes')
    print('CPU replay passed. This verifies the saved data and calculations only.')


if __name__ == '__main__':
    run()
