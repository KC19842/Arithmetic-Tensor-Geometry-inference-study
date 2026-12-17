"""Read-only replay of the supplied measurement summaries. No network or GPU."""
import json, tempfile
from pathlib import Path
from xml.etree import ElementTree
from analyze import score,sha,save
from demo import demo
from figure import build

root=Path(__file__).resolve().parent
folder=root/'results/device'

def run():
    if not __debug__:raise RuntimeError('Use Python without -O.')
    for line in (root/'SHA256SUMS.txt').read_text().splitlines():
        h,name=line.split('  ',1)
        assert sha(root/name)==h,name
    example=demo()
    assert example['permitted_squared_error']==example['global_squared_error']
    verified,summaries,estimates=score(folder)
    assert verified==json.loads((folder/'verification.json').read_text())
    with tempfile.TemporaryDirectory() as tmp:
        for name,rows in [('summary',summaries),('comparisons',estimates)]:
            save(Path(tmp),name,rows)
            assert (Path(tmp)/(name+'.csv')).read_text()==(folder/(name+'.csv')).read_text()
    svg=build()
    ElementTree.fromstring(svg)
    assert svg==(root/'results/overview.svg').read_text(encoding='utf8')
    print('Archive hashes, mathematical checks, trial order, output hashes, paired estimates and figure passed.')
    print(verified)

if __name__=='__main__':
    run()
