"""Outward boxes for optimal ordinary prices in the fixed V11 contract."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT/"global_error"))
import certify
from geometry import UNIT, MICRO, terminal_heights, distance, evaluate, rounded, save
from decisions import PAIRS, blend, median2, order
from all_budgets import PAD, ranking
from trace_inputs import NAMES

Q=1<<26
V=F(1,Q*Q-1)
ALPHA=F(1,1<<23)
BETA=F(1,2)
LOST=F(1,1<<30)
# Aggregate rank deficit, union of two independent sets, even truncation.
assert V+F(3,2*26*(Q-1)) < LOST
assert V < F(1,Q-1)**2 and F(9,2*(Q-1))<ALPHA
assert 2*LOST < F(1,4)
assert F(1,1<<28)==4*LOST
MODES=("exact","numerical","modular","joint")
MODES_SITE=("exact","numerical_site","modular","joint_site")


def ceil(x):
    return x.__ceil__()


def physical(d,y):
    a,b=distance(d,y)
    return a//16,(b+15)//16


@lru_cache(None)
def parameters(key):
    d,n,mask=key
    w=evaluate(key)[3]
    y=terminal_heights(n,mask)
    if d==12:
        # Prefill is global to shared, without a warp endpoint.
        assert key==(12,1,1)
        assert w[0]==w[1]==3*UNIT//4
        return 0,w[0],w[1]
    assert d in (4,16)
    lengths=[physical(16,h)[1] for h in y]
    center=3*UNIT//4 if d==4 else 0
    excess=4*(center+sum(lengths)-w[0])
    # A source pair correction retains a shared consumer diagonal.
    span=(y[-1]-y[0])*UNIT//16
    return excess,w[0]-span,w[1]-span


def atg_excess(chi,width,modular):
    # h(theta,alpha,beta) <= h2(alpha)+(1-alpha)*h2(beta/(1-alpha))
    # <= 25*ALPHA + int(modular). Drop the second term at beta=0.
    beta=BETA if modular else F(0)
    return ceil(((ALPHA+beta)*chi+(25*ALPHA+int(modular))*width)/(1-ALPHA-beta))


def enclose(plan):
    c=plan["counts"]
    # All panels occupy both outer warps. The most distant pair consists
    # of the global source and one outer warp. The shared site is inside.
    _,delta=certify.whole_width(c)
    n=max(t[1] for t in c)
    radii=physical(16,8-8//n)
    lo,hi=certify.price(c)
    assert rounded((lo,hi))==plan["geometry"]
    chi=sum(k*parameters(t)[0] for t,k in c.items())
    assert chi>=0
    direct=[t for t in c if t[0]!=4]
    attain=max(parameters(t)[1] for t in direct)
    attain_hi=max(parameters(t)[2] for t in direct)
    # Objective of the conventional single-label code.
    code=lo-attain_hi,hi-attain
    all_pairs=all(d!=4 and mask.bit_count()==1 for d,n,mask in c)
    max_site=radii[1]+ceil(4*LOST*delta)
    assert 0<attain<=max_site<2*UNIT
    max_num=ceil(2*V*delta)
    gen_num=atg_excess(chi,delta,False)
    gen_joint=atg_excess(chi,delta,True)
    num=max_num if all_pairs else gen_num
    joint=max_site if all_pairs else gen_joint
    assert max_site<=joint and max_num<=num
    boxes={"exact":(lo,hi),"modular":(lo,hi),"code":code,
           "numerical_site":(lo-max_num,hi),"joint_site":(lo-max_site,code[1]),
           "numerical":(max(0,lo-num),hi),"joint":(max(0,lo-joint),code[1]),
           "entropy":(max(0,lo-gen_joint),code[1]),
           "rank_only":(max(0,lo-delta-ceil(4*LOST*delta)),code[1])}
    assert all(0<=a<=b for a,b in boxes.values())
    info=dict(all_pairs=int(all_pairs),outer_single=int(any(d==16 and mask in (1,1<<(m-1)) for d,m,mask in direct)),
              radius_hi=radii[1],delta_hi=delta,excess_hi=chi,
              achieved_lo=attain,any_site_cap=max_site)
    return boxes,info


def compare(plans,boxes,combined=False,rounding=True):
    """Signs certified for every possible set of independent price boxes.

    Shared histograms tie by equality of the optimization problems. The
    widened boxes also cover independently rounded scores at six decimals.
    """
    keys=[tuple(sorted(p["counts"].items())) for p in plans]
    if rounding:
        boxes=[(max(0,a-PAD),b+PAD) for a,b in boxes]
    h=[p["hardware"] for p in plans]
    mh=median2(h)
    ml,mu=(median2([v[j] for v in boxes]) for j in (0,1))
    assert mh>0 and (not combined or ml>0)
    def sign(i,j):
        c=h[i]-h[j] if combined else 0
        if keys[i]==keys[j]:
            assert boxes[i]==boxes[j]
            return "=" if not c else ("<" if c<0 else ">")
        low=mh*(boxes[i][0]-boxes[j][1])+min(c*ml,c*mu)
        high=mh*(boxes[i][1]-boxes[j][0])+max(c*ml,c*mu)
        if high<0:
            return "<"
        if low>0:
            return ">"
        return "?"
    return "".join(sign(i,j) for i,j in PAIRS)


def known(values):
    return "".join("<" if values[i]<values[j] else ">" if values[i]>values[j] else "="
                   for i,j in PAIRS)


def best(signs):
    """Stable winner when proved. Keep all possibilities otherwise."""
    lost=set()
    for c,(i,j) in zip(signs,PAIRS,strict=True):
        if c in "<=":
            lost.add(j)
        elif c==">":
            lost.add(i)
    candidates=tuple(n for i,n in enumerate(NAMES) if i not in lost)
    assert candidates
    return candidates


def micro(interval):
    """Outward bounds to six places, expressed as integers."""
    a,b=interval
    return a*MICRO//UNIT,-((-b*MICRO)//UNIT)
