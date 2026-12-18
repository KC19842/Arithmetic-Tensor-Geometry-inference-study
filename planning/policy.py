"""Finite-pool estimators. Neither the planar price nor the screen is a runtime bound."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"phase2"))
from cases import NAMES, MENU
from prices import exact_price

SAMPLE=2048
RULES=["hardware","geometry","arithmetic","combined","replacement","cut","random"]


def distinct(a,valid):
    """Distinct nonnegative request addresses per warp and load instruction."""
    z=np.sort(np.where(valid,a,-1),axis=-1)
    return int((z[...,0]>=0).sum()+(z[...,1:]!=z[...,:-1]).sum())


def width(keys,positions,active,distance):
    # Terminals on a vertical line. Only min and max heights affect the convex hull.
    ids=keys[active]
    if not ids.size:
        return 0.,0
    y=positions[active]
    order=ids.argsort(kind="stable")
    sorted_id=ids[order]
    start=np.r_[0,1+np.flatnonzero(np.diff(sorted_id))]
    lo=np.minimum.reduceat(y[order],start)
    hi=np.maximum.reduceat(y[order],start)
    half=(np.hypot(distance,lo)+np.hypot(distance,hi)+hi-lo)/2
    return float(half.sum()),len(start)


def waves(indices,valid):
    # A bank can broadcast the same word. Count maximum distinct words in a bank.
    word=indices//8
    tag=(word%32)*1000000+word
    ordered=np.sort(np.where(valid,tag,-1),axis=-1).reshape(-1,32)
    fresh=(ordered>=0)&(ordered!=np.column_stack([np.full(len(ordered),-1),ordered[:,:-1]]))
    warp,offset=np.where(fresh)
    key=warp*32+ordered[warp,offset]//1000000
    levels=np.bincount(key,minlength=len(ordered)*32).reshape(-1,32)
    return int(levels.max(1).sum())


def estimate(x,h,name,resource,hardware,spread=1.,permutation=None):
    """One common trace, including short-lived consumers and explicit CTA staging."""
    n=len(x)
    d=1<<h
    _,block,steps,rows=next(a for a in MENU if a[0]==name)
    blocks=n//(block*steps)
    ids=np.arange(n).reshape(blocks,steps,block)
    if name.endswith("near"):
        ids=np.arange(n).reshape(blocks,block,steps).transpose(0,2,1)
    running=np.ones(ids.shape,dtype=bool)
    if name.startswith("memo"):
        running[:,1]=np.any(x[ids[:,0]]!=x[ids[:,1]],axis=2)
    u=x[ids]
    # Per dynamic round, four products, each with three low-to-high digits.
    left=u[:,:,:,[0,1,0,1],None]
    right=u[:,:,:,[2,3,3,2],None]
    digit=np.arange(3)
    row=(left>>(h*digit))&(d-1)
    col=(right>>(h*digit))&(d-1)
    cell=(digit*d+row)*d+col
    live=np.broadcast_to(running[:,:,:,None,None],cell.shape)
    staged=(row<rows)&live
    direct=live&~staged
    def warp(a):
        return a.transpose(0,1,3,4,2).reshape(-1,32)
    # One auxiliary hyperedge per cell per block-round. Warps are logical consumers.
    key=np.arange(blocks*steps).reshape(blocks,steps,1,1,1)
    label=key*(3*d*d)+cell
    warps=np.arange(block)//32
    if permutation is not None:
        warps=np.random.default_rng(permutation).permutation(block//32)[warps]
    y=np.broadcast_to((spread*((warps+.5)/(block//32)-.5))[None,None,:,None,None],cell.shape)
    wg,unique_g=width(label,y,direct,1.)
    ws,unique_s=width(label,y,staged,.25)
    copies=blocks*rows*d*3
    geo=4*(wg+ws+.75*copies)
    cut=4*(unique_g+.25*unique_s+.75*copies)
    base=warp(cell)
    sectors=distinct(base//64,warp(direct))
    bank=waves(base,warp(staged)) if rows else 0
    gather=distinct(ids.reshape(-1,32)//2,True)
    scatter=distinct(ids.reshape(-1,32)//8,True)
    barriers=blocks if rows else 0
    fill=copies//64
    # Snapshot of addresses offered to the table cache, ignoring issue order.
    requested=np.unique(cell[direct]//64).size
    distinct_sectors=requested+fill//blocks
    footprint=distinct_sectors*32
    sm=hardware["multi_processor_count"]
    occupancy=float(resource["occupancy"])
    live_blocks=min(int(resource["active_blocks"]),max(1,int(np.ceil(int(resource["batch"])/(block*steps*sm)))))
    l1_proxy=max(0,hardware["shared_memory_per_multiprocessor"]-live_blocks*int(resource["dynamic_smem"]))
    l2_proxy=hardware["L2_cache_size"]
    bytes_table=3*d*d//2
    # Capacity model only, in 32-byte sector equivalents. No fitted constants.
    global_requests=sectors+fill
    l1_excess=max(0,1-l1_proxy/max(1,footprint))
    l2_excess=max(0,1-l2_proxy/bytes_table)
    exposed=global_requests*(1+l1_excess+3*l2_excess)
    active=int(running.sum())
    barrier_work=barriers*(block//32)
    hardware_cost=(exposed+gather+scatter+bank+barrier_work+active/4)/np.sqrt(occupancy)
    return dict(plan=name, sample=n, evals=active, query_sectors=gather, output_sectors=scatter,
                lookup_sectors=sectors, fill_sectors=fill, shared_reads=int(staged.sum()),
                bank_waves=bank, barriers=barriers, table_footprint=footprint,
                l1_proxy=l1_proxy,l2_capacity=l2_proxy,occupancy=occupancy,
                hardware=round(float(hardware_cost),6),geometry=round(geo,6),arithmetic=round(exact_price(geo,spread),6),
                cut=cut)


def trace(x,h,resources,hardware):
    return [estimate(x[:SAMPLE],h,name,dict(resources[name],batch=len(x)),hardware) for name in NAMES]


def proposals(features,seed,prior=None):
    def scaled(k):
        col=np.array([float(row[k]) for row in features])
        return col/np.median(col)
    conv=scaled("hardware")
    geometry=scaled("geometry")
    scores=dict(hardware=conv,geometry=geometry,arithmetic=scaled("arithmetic"),
                combined=conv+geometry,replacement=conv+scaled("cut"),cut=scaled("cut"),
                random=np.random.default_rng(seed+3731).random(len(conv)))
    if prior is not None:
        scores["prior"]=np.array([prior[name] for name in NAMES])
    return {rule:[NAMES[i] for i in np.argsort(row,kind="stable")] for rule,row in scores.items()}


def screen(features):
    # Coarser two-site product price. One aggregate global/local cut per consumer block-round.
    # Keep half, break ties in declared menu order. No profile data consulted.
    return sorted(NAMES,key=lambda name:features[NAMES.index(name)]["cut"])[:len(NAMES)//2]
