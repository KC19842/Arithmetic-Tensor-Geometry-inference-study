"""Exhaustive sensitivity to arbitrary coordinates assigned to mode axes.
Use only the completed calibration scans. No timing samples are added.
"""
import itertools,json,math
from pathlib import Path
from analyze import rho,write
from geometry import wire_cost

ROOT=Path(__file__).resolve().parent/'results'
AXES=(0,1,2,3)
DIMS=(4,7,4,7)
OUTPUT=(5,9,3,5)

def score(order,batch,pos):
    shape=list(DIMS)
    value=0.
    for i,j in zip(order,order[1:]):
        shape[i]=OUTPUT[i]
        value+=wire_cost([(pos[i],0),(pos[j],0)],math.prod(shape)*batch)
    return value

def conventional_path(pos):
    # Compare the two contiguous traversals by the sum of temporary sizes.
    def elements(order):
        shape=list(DIMS)
        count=0
        for i in order[:-1]:
            shape[i]=OUTPUT[i]
            count+=math.prod(shape)
        return count
    forward=tuple(sorted(AXES,key=pos.__getitem__))
    return min((forward,forward[::-1]),key=lambda p:(elements(p),p))

def analyze(folder):
    result=[]
    mappings=list(itertools.permutations(AXES))
    for experiment in ('primary','repeat'):
        records=json.loads((folder/experiment/'order_scan.json').read_text(encoding='utf-8'))
        for batch in sorted({r['batch'] for r in records}):
            scan={tuple(map(int,r['order'])):r for r in records if r['batch']==batch}
            assert len(scan)==24
            times=[scan[o]['ms'] for o in mappings]
            for sites in mappings:
                scores=[score(o,batch,sites) for o in mappings]
                if sites==AXES:
                    assert all(math.isclose(s,scan[o]['axes']) for s,o in zip(scores,mappings))
                # Use the same lexicographic order for ties as the main planner.
                k=min(range(len(scores)),key=scores.__getitem__)
                simple=conventional_path(sites)
                result.append(dict(run=experiment,batch=batch,
                    sites=''.join(map(str,sites)),original=sites==AXES,
                    conventional=scan[simple]['order'],same_as_conventional=simple==mappings[k],
                    chosen=scan[mappings[k]]['order'],min_score=scores[k],
                    tied=sum(math.isclose(v,scores[k],abs_tol=1e-12) for v in scores),
                    rho=rho(scores,times),time_ms=times[k],
                    over_fastest=times[k]/min(times),over_size=times[k]/scan[(3,2,0,1)]['ms']))
    write(folder/'placement_check.csv',result)
    summary=[]
    for experiment in ('primary','repeat'):
        for n in (1,16,64):
            rows=[r for r in result if r['run']==experiment and r['batch']==n]
            original=next(r for r in rows if r['original'])
            row=dict(run=experiment,batch=n,assignments=len(rows),orders=len({r['chosen'] for r in rows}),
                     matches=sum(r['same_as_conventional'] for r in rows),
                     original=original['chosen'],same=sum(r['chosen']==original['chosen'] for r in rows),
                     as_fast_as_original=sum(r['time_ms']<=original['time_ms'] for r in rows),
                     faster_than_size=sum(r['over_size']<1 for r in rows),
                     fastest=min(r['over_fastest'] for r in rows),slowest=max(r['over_fastest'] for r in rows),
                     min_rho=min(r['rho'] for r in rows),max_rho=max(r['rho'] for r in rows))
            print(row)
            summary.append(row)
    write(folder/'placement_summary.csv',summary)
if __name__=='__main__':
    analyze(ROOT)
