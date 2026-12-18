"""Score four-code requests with the V5 model and one selected exact kernel.

Default demonstration uses held-out pairs. A custom .npy input must be a
nonempty integer matrix [N,4] with unsigned values below 2**(3*h).
"""
import argparse
import json
import sys
import numpy as np
from pathlib import Path
from cases import ROOT, prepare, sha, score

HAS_A=(ROOT/"packing/symmetry.py").is_file()
HAS_B=(ROOT/"planning/live.py").is_file()
PLANNERS=("guard","hardware","geometry","arithmetic","combined","replacement",
          "prior","random","cut5","prior5","tune10")
METHODS=["packed","byte"]
if HAS_A:
    METHODS+=["adaptive","triangular","blocked"]
    sys.path.insert(0,str(ROOT/"packing"))
if HAS_B:
    METHODS+=list(PLANNERS)
    sys.path.insert(0,str(ROOT/"planning"))


def validate(x,h):
    if (h not in (7,8,9) or x.dtype.kind not in "iu" or x.ndim!=2 or x.shape[1]!=4 or
            not 1<=len(x)<=1<<30 or x.min()<0 or x.max()>=1<<(3*h)):
        raise ValueError("Invalid query shape, integer type or code range")
    return np.ascontiguousarray(x,dtype=np.int32)


def arrange(x,h,policy,seed,resources):
    if policy not in METHODS:
        raise ValueError("The requested method is not in this snapshot")
    if policy=="adaptive":
        from adaptive import choose
        return [choose(x)]
    if policy in PLANNERS:
        if len(x)<2048:
            return ["packed"]
        from live import shortlist,profile
        cached=profile(resources) if policy not in ("guard","cut5","random","tune10") else None
        return shortlist(x,h,policy,seed,cached)
    return [policy]


def layout(f,choices):
    if choices==["byte"]:
        return f
    if choices[0] in ("triangular","blocked"):
        from symmetry import fold
        return fold(f,1 if choices[0]=="triangular" else 16)
    return np.ascontiguousarray(f[:,:,::2]|(f[:,:,1::2]<<4))


def run_gpu(x,h,choices,table,seed):
    import torch
    from device import Module
    torch.cuda.set_device(0)
    dev=torch.cuda.get_device_properties(0)
    hw={key:getattr(dev,key) for key in ("major","minor","shared_memory_per_block",
                                        "max_threads_per_multi_processor")}
    n=len(x)
    padded=np.pad(x,((0,(-n)%1024),(0,0))) if n%1024 else x
    fold=choices[0] in ("triangular","blocked")
    mod=Module(h,hw,plan=len(choices)>1,enabled=None if fold else choices,fold=fold)
    stream=torch.cuda.Stream()
    try:
        with torch.cuda.stream(stream):
            xg=torch.from_numpy(padded).cuda()
            table_g=torch.from_numpy(table).cuda()
            y=torch.empty(len(padded),device="cuda",dtype=torch.int32)
            if len(choices)>1:
                from live import tune
                name,_=tune(mod,choices,xg,None,table_g,y,np.random.default_rng(seed),stream)
            else:
                name=choices[0]
                mod.launch(name,xg,table_g,y)
            result=y[:n].cpu().numpy()
    finally:
        mod.close()
    return name,np.where(result>=1<<25,result-(1<<26),result).astype(np.int32)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,help="Integer .npy file, shape (N,4)")
    p.add_argument("--output",type=Path,help="Save signed int32 .npy scores to a new file")
    p.add_argument("--h",type=int,default=8,choices=(7,8,9))
    p.add_argument("--method",choices=METHODS,default="packed")
    p.add_argument("--pattern",choices=("pairs","anchor","stride","repeat256","uniform"),default="pairs")
    p.add_argument("--seed",type=int,default=3121)
    p.add_argument("--profile",type=Path,default=ROOT/"planning/results")
    p.add_argument("--cpu",action="store_true",help="Show shortlist and score using NumPy")
    a=p.parse_args()
    with np.load(ROOT/"scores/results/model.npz",allow_pickle=False) as data:
        model=dict(data)
    x=(np.load(a.input,allow_pickle=False) if a.input else
       prepare(model,a.h,65536,a.pattern,a.seed)[0])
    x=validate(x,a.h)
    f=model[f"f{a.h}"]
    choices=arrange(x,a.h,a.method,a.seed,a.profile)
    table=layout(f,choices)
    reference=score(x,f,a.h).astype(np.int32)
    if a.cpu:
        name,output="cpu_reference",reference
    else:
        name,output=run_gpu(x,a.h,choices,table,a.seed)
        np.testing.assert_array_equal(output,reference)
    if a.output:
        with a.output.open("xb") as target:
            np.save(target,output,allow_pickle=False)
    print(json.dumps(dict(h=a.h,requests=len(x),requested=a.method,choices=choices,executed=name,
                          table_bytes=table.nbytes,scores_sha256=sha(output),sample=output[:8].tolist())))


if __name__=="__main__":
    main()
