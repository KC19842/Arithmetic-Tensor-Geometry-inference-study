"""Two-terminal sharing screen, independent of the hardware and ranking traces.

Inputs are packed code queries, field depth and a fixed candidate list. No device,
compilation, table values or measured times are required. Returns a heuristic order.
"""
import numpy as np
from policy import NAMES, SAMPLE


def guard(x):
    z=x[:SAMPLE].reshape(-1,256,4)
    same=np.all(z[:,:128]==z[:,128:],axis=2)
    lead=["memo_far","g256","packed"] if same.sum()*2>same.size else ["g256","packed","g64"]
    return lead+[a for a in NAMES if a not in lead]


def cut_prices(x,h):
    # Group four calls per field in each round. Group ids and addresses together
    # fit in uint32 throughout the supported panel.
    d=1<<h
    if h not in (7,8,9) or x.shape[0]<SAMPLE or x.shape[1:]!=(4,) or x.dtype!=np.int32:
        raise ValueError("Expected at least 2048 rows with four int32 codes, h=7,8,9")
    x=x[:SAMPLE]
    if x.min()<0 or x.max()>=d**3:
        raise ValueError("Invalid code")
    z=x.reshape(-1,256,4)
    far=np.all(z[:,:128]==z[:,128:],axis=2)
    near=np.all(z[:,::2]==z[:,1::2],axis=2)
    fields=np.arange(3,dtype=np.uint32)
    parts=(x.astype(np.uint32)[:,:,None]>>(fields*h))&(d-1)
    cells=((fields*d+parts[:,[0,1,0,1]])*d+parts[:,[2,3,3,2]]).reshape(len(x),12)
    groups=np.arange(SAMPLE,dtype=np.uint32)
    stride=3*d*d

    def count(a):
        t=np.sort(a.reshape(-1))
        return int(t.size!=0)+int(np.count_nonzero(t[1:]!=t[:-1]))

    tags=cells+(groups//128*stride)[:,None]
    p=count(tags)
    tags=tags.reshape(-1,2,128,12)
    first=count(tags[:,0])
    memo_far=first+count(tags[:,1][~far])
    tags=(cells+((2*(groups//256)+groups%2)*stride)[:,None]).reshape(-1,128,2,12)
    first=count(tags[:,:,0])
    two_near=first+count(tags[:,:,1])
    memo_near=first+count(tags[:,:,1][~near])
    tags=cells+(groups//64*stride)[:,None]
    small=count(tags)
    tags=cells+(groups//256*stride)[:,None]
    labels=np.unique(tags.ravel())
    large=len(labels)
    row=(labels//d)%d
    prices=dict(packed=4*p,g64=4*small,g256=4*large,two_near=4*two_near,two_far=4*p,
                memo_near=4*memo_near,memo_far=4*memo_far)
    for r in (8,32,64):
        copied=3*(SAMPLE//1024)*d*r
        prices[f"tile{r}"]=4*large-3*int(np.count_nonzero(row<r))+3*copied
    return prices


def retain(x,h,k=5):
    if k<1 or k>len(NAMES):
        raise ValueError("Invalid number to retain")
    values=cut_prices(x,h)
    return sorted(NAMES,key=lambda name:values[name])[:k]
