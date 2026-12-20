"""A second group-354 test. No individual remote word predicts the error class."""
from itertools import combinations
from fractions import Fraction as F
from math import log2
from collections import Counter
from evidence import require,write
from geometry16 import width,S
from residuals import Q
from relay import lg,enclosure
from mixed16 import shifts

N=1<<16
P0=21299
P2=P0
P1=N-P0-P2
PAIRED=9176
L=256
SEED=1<<32
COORDS=(-7,-5,5,7)
SIDES=((-7,5),(-5,7))


def kind(sector):
    if sector<P0:
        return "zero",()
    i=sector-P0
    if i<PAIRED:
        return "pair",SIDES[i%2]
    if i<P1:
        return "one",(COORDS[i%4],)
    return "two",(COORDS[(i-P1)%4],)


def ordered(x,y,u,v):
    # Remote coordinates at -7,-5,+5,+7 respectively.
    return ((x,u),(y,v),(x,u),(y,v))


def mate(x,y,u,v):
    # Disjoint pairs of sectors. The map on the changed high letter is an involution.
    z=x^y
    require(z<PAIRED or P0<=z<P0+PAIRED)
    a=z%P0
    shift=a^(a+P0)
    return (x^shift,y,u,v) if a%2==0 else (x,y^shift,u,v)


def row(x,y,u,v,seed):
    s=x^y
    typ,legs=kind(s)
    target=ordered(x,y,u,v)
    cells={target:Q}
    if typ=="pair" or s<PAIRED:
        cells[ordered(*mate(x,y,u,v))]=1 if typ=="pair" else Q*Q
    elif typ in ("one","two"):
        idx=COORDS.index(legs[0])
        for e in ((1+seed%(L-1),) if typ=="one" else shifts(seed)):
            bad=list(target)
            a,b=bad[idx]
            bad[idx]=(a,b^e)
            cells[tuple(bad)]=1
    return cells


def activation_lower(c,t,r):
    """Lower bound on the loss *charged by* the local activation count rule."""
    if not t:
        return -lg(c)
    if r==1:
        return -lg(max(c,t))
    u=1/(1+2**((log2(float(c))-log2(float(t)))/float(1-r)))
    z=F(max(1,min(10**12-1,round(10**12*u))),10**12)
    low=lambda x:enclosure(x)[0]
    # Tangent-line majorant for the binary entropy, over both endpoint weights.
    small=-max(lg(c)-(1-r)*low(1-z),lg(t)-(1-r)*low(z))
    large=r-lg(c+t)
    return min(small,large)


def run(plans,out):
    g=plans["354"][2]
    h=dict(g.types)
    require(h[16,8,65]>=6 and h[16,8,130]>=6 and h[16,8,8]>=8)
    require(h[16,8,129]>0)
    table=Counter()
    count=0
    for i in range(N):
        typ,support=kind(i)
        table[typ,support]+=1
        x=(997*i+15)%N
        y=x^i
        u,v=i%256,i//256
        seed=i*65537
        cells=row(x,y,u,v,seed)
        target=ordered(x,y,u,v)
        require(all(round(F(a,Q))%Q==int(w==target) for w,a in cells.items()))
        count+=len(cells)
        if typ=="pair":
            pair=mate(x,y,u,v)
            require(mate(*pair)==(x,y,u,v) and pair[0]^pair[1]<PAIRED)
            require(row(*pair,seed)=={k:a*Q for k,a in cells.items()})
        else:
            require(sum((a%Q)**2 for a in cells.values())==int(typ=="one")+2*int(typ=="two"))
    require(P1+2*P2==N and sum(table.values())==N and PAIRED%4==0)
    c,d=F(P0,N),F(P1,N)
    _,whi=width(16,-7,7)
    beta=F(width(16,-7,5)[0],whi)
    tests=[]
    def add(label,x):
        require(x>F(3,2),label,x)
        tests.append(dict(rule=label,charged_loss_lower=str(x),floor_femto=(x*10**15).__floor__()))
    add("label_cover_clean",-beta*lg(c))
    add("label_cover_two_terms",1-beta*lg(c+d))
    add("label_cover_L_ge_3",-lg(F(1,3)))
    add("consistent_pivots",-lg(c))
    add("one_reader_relay",-lg(max(c,d)))
    subsets=[]
    for n in range(1,5):
        for subset in combinations(COORDS,n):
            a=sum(v for (k,legs),v in table.items() if k in ("one","pair") and set(legs)&set(subset))
            rho=F(1) if {-7,7}<=set(subset) else F(width(16,min(subset),max(subset))[0],whi)
            loss=activation_lower(c,F(a,N),rho)
            # A sign test restricted to this subset cannot see a changed label
            # unless both of that label's remote copies are present.
            visible={v for pair in SIDES if set(pair)<=set(subset) for v in pair}
            p=c
            if visible:
                for (k,legs),v in table.items():
                    if k in ("one","two") and legs[0] in visible:
                        p+=F(v,N)*(F(128 if k=="one" else 64,255)+F(255*(1 if k=="one" else 254),SEED))
            sign=F((max(visible)-min(visible))*S,16*whi) if visible else F()
            subsets.append(dict(heights=" ".join(map(str,subset)),hit_one=a,
                activation_lower=str(loss),remote_sign_lower=str(sign-lg(p))))
    write(out/"hidden_subsets.csv",subsets)
    add("any_subset_activation",min(F(r["activation_lower"]) for r in subsets))
    add("any_subset_sign",min(F(r["remote_sign_lower"]) for r in subsets))
    write(out/"hidden_tests.csv",tests)
    # Certified positive result for the sparse lift specified above only.
    mass=F(N-2*PAIRED,N)
    gamma2=mass**2/(mass+F(N-PAIRED,N*Q*Q))
    require(2*gamma2**2>1)
    return dict(high_cardinality=N,low_cardinality=L,checked_sectors=N,checked_entries=count,
                n0=P0,n1=P1,n2=P2,matched=PAIRED,remaining_mass=str(mass),cosine_squared=str(gamma2),
                sparse_lift_loss_upper=str(lg(1/gamma2)))
