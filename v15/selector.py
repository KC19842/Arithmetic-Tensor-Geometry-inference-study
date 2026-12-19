"""Conventional V15 schedule chooser for the ten-plan V6 menu. No device calls."""
from functools import lru_cache
import json
import math
from pathlib import Path
from statistics import median

FOLDER=Path(__file__).resolve().parent/"results"/"selector"


@lru_cache(None)
def _rules():
    return json.loads((FOLDER/"rules.json").read_text(encoding="utf8"))


def shortlist(depth,queries,prefix=None,probes=0):
    """Return one schedule or an ordered three-candidate list in V6 kernel names."""
    if depth not in (7,8,9) or queries not in (8192,16384,32768,65536,131072):
        raise ValueError("Unmeasured depth or query count")
    if probes not in (0,3):
        raise ValueError("Only zero or three probes were calibrated")
    key=f"{int(depth)}/{int(queries)}"
    if not probes:
        if prefix is None or len(prefix)<2048:
            raise ValueError("Expected at least 2048 ordered rows of four query integers")
        import numpy as np
        a=np.asarray(prefix[:2048])
        if a.shape!=(2048,4) or a.dtype.kind not in "iu":
            raise ValueError("Expected an integer array with four columns")
        key+=f"/{int(np.array_equal(a[256:],a[:-256]))}"
    return tuple(_rules()[key])


def choose(depth,queries,prefix=None,measure=None):
    """If provided, measure receives the three choices and returns five block times per name."""
    names=shortlist(depth,queries,prefix,3 if measure is not None else 0)
    if measure is None:
        return names[0]
    samples=measure(names)
    if set(samples)!=set(names) or not all(len(samples[p])==5 and
        all(math.isfinite(x) and x>0 for x in samples[p]) for p in names):
        raise ValueError("Expected five positive finite selection blocks per requested plan")
    return min(names,key=lambda name:median(samples[name]))


def run(out):
    import gzip
    import numpy as np
    from support import HERE,MODEL,NAMES,read,require,record,digest
    import cases
    source=HERE/"raw/confirm/model.json"
    data=read(source)
    require(data["best"]=={"0":"period","3":"hn"})
    rules={key:sorted(NAMES,key=cost.__getitem__)[:1 if key.count("/")==2 else 3]
           for key,cost in data["cost"].items()}
    require(len(rules)==45)
    record(out/"rules.json",rules)
    # Test the generated rules rather than assuming the release already exists.
    global FOLDER
    FOLDER=out
    _rules.cache_clear()
    tables=dict(np.load(MODEL,allow_pickle=False))
    groups=cases_seen=0
    for path in sorted(source.parent.glob("group*.json.gz")):
        with gzip.open(path,"rt",encoding="utf8") as stream:
            batch=json.load(stream)
        spec=batch[0]["case"]
        h=spec["h"]
        prefix=cases.prepare(tables,h,131072,spec["kind"],spec["seed"])[0][:2048]
        require(cases.sha(prefix)==spec["prefix_sha"])
        groups+=1
        for row in batch:
            n=row["case"]["n"]
            for b,method in ((0,"period"),(3,"hn")):
                decision=next(r for r in row["decisions"] if (r["probes"],r["method"])==(b,method))
                require(shortlist(h,n,prefix,b)==tuple(decision["shortlist"].split()))
                def probe(requested):
                    return {p:[t[i.index(p)] for label,_,i,t in row["blocks"] if label=="select"] for p in requested}
                require(choose(h,n,prefix,probe if b else None)==decision["chosen"])
            cases_seen+=1
    require(groups==288 and cases_seen==2400)
    for bad in [(6,8192,prefix,0),(8,4000,prefix,0),(8,8192,[],0),(8,8192,prefix,1)]:
        try:
            shortlist(*bad)
        except ValueError:
            continue
        raise AssertionError(bad[:2])
    require(choose(8,8192,measure=lambda names:{n:[1]*5 for n in names})==shortlist(8,8192,probes=3)[0])
    record(out/"summary.json",dict(model_sha256=digest(source),groups=groups,cases=cases_seen,
           lists_checked=cases_seen*2,selections_checked=cases_seen*2,tie_check=True,rejected_inputs=4))
    print("Verified",cases_seen*2,"conventional decisions",flush=True)


if __name__=="__main__":
    from support import compare_or_write
    compare_or_write(run,FOLDER)
