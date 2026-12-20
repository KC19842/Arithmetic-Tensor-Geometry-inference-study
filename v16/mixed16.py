"""An admissible count/profile obstruction embedded in the actual group 354 g256 shape.

This is a witness against specific *tests*. A different local map proves the target on it.
The calculation enumerates the controlling sectors and uses exact symmetry counts elsewhere.
"""
from collections import Counter
from fractions import Fraction as F
from evidence import require,write
from residuals import Q
from bounds16 import log2_enclose
from geometry16 import S,width,radius

N=1<<16                       # high portion of six 16-symbol outer labels
L=1<<8                        # remaining low portion
SEED=1<<32                    # eight private, non-outer labels
CLEAN=N//3
BOTH=CLEAN                    # two-error rows, same count as clean
PAIRS=9830                    # one consistent off-target residual, paired bijectively
LOCAL=1704                    # one deterministic off-target shift
REST=N-CLEAN-PAIRS-LOCAL-BOTH # one shift selected by private seed
MIXED=PAIRS+LOCAL+REST


def catalog(high):
    if high<CLEAN:
        return "clean","none",0
    high-=CLEAN
    if high<PAIRS:
        return "pair","both",1
    high-=PAIRS
    if high<LOCAL:
        return "local","right" if high%2 else "left",1
    high-=LOCAL
    if high<REST:
        return "one","right" if high%2 else "left",1
    return "two","right" if (high-REST)%2 else "left",2


def shifts(seed):
    # Uniform up to the final incomplete block of the 2^32 private seeds.
    r=seed%((L-1)*(L-2))
    i,j=divmod(r,L-2)
    return 1+i,1+j+int(j>=i)


def row(high,low,seed):
    """Sparse row of T=QZ. Unlisted entries vanish. All other remote factors are correct."""
    kind,side,_=catalog(high)
    word=lambda h,x,y:(h,x,h,y)
    entries={word(high,low,low):Q}
    if kind=="clean":
        if high<PAIRS:
            entries[word(high+CLEAN,low,low)]=Q*Q
    elif kind=="pair":
        entries[word(high-CLEAN,low,low)]=1
    else:
        a,b=shifts(seed)
        offsets=(a,b) if kind=="two" else (1,) if kind=="local" else (seed%(L-1)+1,)
        for mask in offsets:
            x=low^mask
            entries[word(high,x,low) if side=="left" else word(high,low,x)]=1
    return entries


def permute(h,x,leg):
    k,s,_=catalog(h)
    return x^1 if k=="local" and s==leg else x


def decode(high,low,seed):
    entries=row(high,low,seed)
    for key,v in entries.items():
        require(round(F(v,Q))%Q==int(key==(high,low,high,low)))
    k,side,d=catalog(high)
    require(sum((v%Q)**2 for v in entries.values())==d)
    if k in ("local","clean"):
        divisor=1 if k=="local" else Q
        odd=[]
        for (a,b,c,e),v in entries.items():
            require(v%divisor==0)
            if (v//divisor)%2:
                odd.append((a,permute(a,b,"left"),c,permute(c,e,"right")))
        require(odd==[(high,low,high,low)])
    return len(entries)


def run(plans,out):
    z=plans["354"][2]
    counts=dict(z.types)
    require(z.name=="g256" and counts[16,8,129]>=6 and counts[16,8,8]>=8)
    require(2*BOTH+MIXED==N and PAIRS<=CLEAN)
    stats=Counter()
    entries=0
    for h in range(N):
        kind,side,d=catalog(h)
        stats[kind,side,d]+=1
        s=(h*65537)%(SEED)
        j=h%L
        entries+=decode(h,j,s)
        if kind=="pair":
            paired=row(h-CLEAN,j,s)
            require({k:v*Q for k,v in row(h,j,s).items()}==paired)
    # Enumerate every ordered pair of nonzero distinct offsets.
    domain=(L-1)*(L-2)
    pairs={shifts(i) for i in range(domain)}
    require(len(pairs)==domain and all(0<x<L and 0<y<L and x!=y for x,y in pairs))
    require(all(permute(h,permute(h,0,s),s)==0 for h in range(N) for s in ("left","right")))
    write(out/"mixed_classes.csv",[dict(kind=k,site=s,off=d,sectors=v) for (k,s,d),v in sorted(stats.items())])
    mono=max(F(CLEAN,N),F(CLEAN+MIXED,2*N),F(1,3))
    # Any sign-product preserving the entire target, independent of A. For fixed
    # context the two changed legs induce the same two-coloring up to global sign.
    one=max(F(2*a*(L-a),L*(L-1)) for a in range(L+1))
    two=max(F(a*(L-a)*(L-2),L*(L-1)*(L-2)) for a in range(L+1))
    require((one,two)==(F(128,255),F(64,255)))
    sign=F(CLEAN+LOCAL+REST*(one+F(L-1,SEED))+BOTH*(two+F(domain,SEED)),N)
    # An L=2 filter confined to A and one end can kill at most these one-error rows.
    # For the three-term variant with a repeated support count both sides optimistically.
    single=max(sum(n for (_,s,d),n in stats.items() if d==0 or d==1 and s in ("both",a))
               for a in ("left","right"))
    three=CLEAN+MIXED+(BOTH+1)//2
    _,whi=width(16,-7,7)
    rlo=F(radius(16,7)[0],16*whi)
    rho=F(7*S,8*whi)
    lines=[]
    def loss(rule,density,selector=F(),expected=False):
        lo,hi=log2_enclose(1/density)
        require(hi+selector<F(3,2) if expected else lo+selector>F(3,2),rule)
        lines.append(dict(rule=rule,fraction=str(density),selector=str(selector),
              side="below" if expected else "above",loss_lower_atto=((lo+selector)*10**18).__floor__(),
              loss_upper_atto=((hi+selector)*10**18).__ceil__()))
    loss("whole_word_counts",mono)
    loss("consistent_rank_pivots",F(CLEAN,N))
    loss("remote_sign_clean_upper",sign,rho)
    loss("one_end_L2_counts",F(single,N),rlo)
    # Even the optimistic log2(1+2^r) charge exceeds log2(1+1.63) in this geometry.
    require(rlo>F(71,100) and F(163,100)**100<2**71)
    loss("one_end_L3_counts",F(three,N),log2_enclose(F(263,100))[0])
    kept=F(CLEAN+LOCAL,N)
    loss("local_permutation",kept,expected=True)
    write(out/"mixed_tests.csv",lines)
    return dict(group=354,plan=z.name,assignment_bits=z.bits,high_sectors=N,low_symbols=L,
                private_seeds=SEED,verified_sample_entries=entries,ordered_offset_pairs=domain,
                clean=CLEAN,paired=PAIRS,local=LOCAL,seeded_one=REST,seeded_two=BOTH,
                energy_per_row="1",recovered_fraction=str(kept),permutation_loss_upper=str(log2_enclose(1/kept)[1]))
