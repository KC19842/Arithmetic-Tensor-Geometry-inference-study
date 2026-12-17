"""Offline replay with NumPy. Checks all saved decisions and paired GPU summaries."""
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
from contextlib import redirect_stdout
from io import StringIO
import argparse
from analyze import analyze,sha,read
import exact,allocation,seven,audit

ROOT=Path(__file__).resolve().parent
RESULTS=ROOT/'results'

def verify(full=True):
    if not __debug__:raise RuntimeError('Run without -O')
    manifest=ROOT/'SHA256SUMS.txt'
    if manifest.exists():
        entries=manifest.read_text(encoding='utf8').splitlines()
        for line in entries:
            h,s=line.split('  ',1)
            assert sha((ROOT/s).read_bytes())==h,s
        print('Passed all',len(entries),'archive checksums.',flush=True)
    with TemporaryDirectory() as tmp:
        where=Path(tmp)
        if full:
            audit.audit(where)
        allocation.run(where)
        seven.run(where)
        exact.run(where)
        for f in where.glob('*.csv'):
            assert read(f)==read(RESULTS/f.name),f.name
        for p,f in zip(read(RESULTS/'widths.csv'),read(RESULTS/'fixed.csv'),strict=True):
            for k in ('n','q','blocked','ordinary','cover'):
                assert p[k]==f[k]
            assert int(f['fixed_minimum'])<=int(p['reduced'])
            if p['exact']=='1':assert f['fixed_minimum']==p['reduced']
        for name in ('timing','repeat'):
            folder=RESULTS/name
            analyze(folder,where,regenerate=full and name=='timing')
            for k in ('summary.csv','comparisons.csv'):
                assert read(where/k)==read(folder/k),k
        for a,b in zip(read(RESULTS/'timing/setup.csv'),read(RESULTS/'repeat/setup.csv'),strict=True):
            for k in ('n','q','method','width','physical_width','hashes','factor_bytes'):assert a[k]==b[k]
        for a,b in zip(read(RESULTS/'timing/trials.csv'),read(RESULTS/'repeat/trials.csv'),strict=True):
            for k in ('n','q','seed','panel','trial','position','method','sha256'):assert a[k]==b[k]
        from figure import build
        svg=build()
        ElementTree.fromstring(svg)
        assert svg==(RESULTS/'overview.svg').read_text(encoding='utf8')
        print('All CPU checks passed.', 'Factor arrays rebuilt.' if full else 'Explicit factor rebuild skipped.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--quick',action='store_true',help='Skip large explicit factor reconstruction')
    verify(not parser.parse_args().quick)
