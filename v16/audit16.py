"""Independent finite consistency checks for the V15 proof audit, using integers only."""
from itertools import product,combinations
from collections import Counter
from math import comb,prod
from fractions import Fraction as F
from random import Random
from evidence import require,write

Q=1<<26


def plane_counts(out):
    # The images of the four matrix units are planar column vectors a,b,c,d.
    # Enumerate without choosing output coordinates after the trial.
    result=[]
    for p in (2,3,5):
        v=list(product(range(p),repeat=2))
        add={(a,b):tuple((x+y)%p for x,y in zip(a,b)) for a,b in product(v,repeat=2)}
        inv={(a,b):(a[0]*b[1]-a[1]*b[0])%p!=0 for a,b in product(v,repeat=2)}
        hist=Counter()
        for a,b,c,d in product(v,repeat=4):
            if not any(inv[pair] for pair in combinations((a,b,c,d),2)):
                continue
            h=sum((inv[a,b],inv[c,d],inv[add[a,c],add[b,d]]))
            k=sum((inv[a,c],inv[b,d],inv[add[a,b],add[c,d]]))
            require(h+k>0,p,a,b,c,d)
            hist[h,k]+=1
        require(sum(hist.values())==(p**4-1)*(p**4-p))
        result.extend(dict(field=p,first_directions=h,second_directions=k,rank_two_maps=n)
                      for (h,k),n in sorted(hist.items()))
    write(out/"plane_check.csv",result)
    return sum(r["rank_two_maps"] for r in result)


def tight_check(out):
    # Last two coordinates specify the edge. The last case has a shared fifth slice.
    examples=[
        ("four_plus_one",[(0,0),(0,1),(0,2),(0,3),(1,0)],[1,2,2,2,3]),
        ("cross",[(0,0),(1,0),(2,0),(0,1),(0,2)],[1]*5),
        ("disjoint",[(0,0),(0,1),(1,0),(1,1),(2,2)],[1]*5),
        ("hook",[(0,0),(0,1),(1,0),(1,1),(0,2),(2,0)],[2]*4+[1,1])]
    rows=[]
    for name,edges,masses in examples:
        legs=[Counter(),Counter(),Counter()]
        b,c=((0,3,7),(0,1,7)) if name=="hook" else (range(0,16,4),range(4))
        # Slice names are cell sums. Verify the exact coincidence pattern.
        symbols=[b[x]+c[y] for x,y in edges]
        require(len(set(symbols))==5 and (len(symbols)==5 or symbols[-1]==symbols[-2]))
        for a,(x,y),n in zip(symbols,edges,masses,strict=True):
            for h,i in zip(legs,(-a,x,y)):
                h[i]+=n
        # Check all factors directly, including the three different marginal totals.
        d=prod(F(sum(h.values()),m)**m for h in legs for m in h.values())
        threshold=2**(5*sum(masses))
        require(d>threshold)
        rows.append(dict(graph=name,masses=" ".join(map(str,masses)),
            counts=" | ".join(" ".join(map(str,sorted(h.values()))) for h in legs),
            entropy_ratio=str(d/threshold)))
    write(out/"rank5_check.csv",rows)
    return len(rows)


def grid_check(out):
    # Determinant bounds in the rank and local plane steps, squared to avoid all roots.
    bounds=[]
    for r in range(9):
        for s in range(9-r):
            u=comb(r+s,s)**2*8**r
            require(u<Q**2)
            bounds.append(dict(rank=r,added=s,squared_bound=u))
    write(out/"minor_check.csv",bounds)
    require(all(F(16,k)**k<=16**2 for k in range(1,5)) and 64**4<Q)
    # Include every admissible exact target valuation and every possible retained
    # multiplier valuation. No probability assumption in the check on a retained row.
    rng=Random(160145)
    cells=0
    for v in range(27):
        for h in range(1,26):
            y=1<<v
            r=(1<<h)+1
            factor=1<<(v+h)
            require((y*(r-1))//factor%2==1 and Q*Q%(2*factor)==0)
            for w in (r,1,3,5,Q-1):
                for lift in (0,-1,1,-rng.getrandbits(512),rng.getrandbits(512)):
                    # Unweighted and weighted local terms use the identical lift.
                    x=y*int(w==r)+7*int(w==1)+Q*Q*lift
                    a=w*x-x
                    require(a%factor==0 and (a//factor)%2==int(w==r))
                    cells+=1
    return cells


def cover_check(out):
    # Local translations on a single label at all of its readers. Two copies
    # test the central first-hit partition and all possible nonempty subsets.
    trial=[]
    for alphabet,n in ((2,3),(3,2),(4,2),(5,2)):
        words=list(product(range(alphabet),repeat=n))
        for mask in range(1,1<<alphabet):
            kept=[w for w in words if all(mask>>x&1 for x in w)]
            blocks=[{tuple((x+y)%alphabet for x,y in zip(t,w)) for w in kept} for t in words]
            unseen=set(words)
            total=Counter()
            m=0
            while unseen:
                b=max(blocks,key=lambda t:len(t&unseen))
                chosen=unseen&b
                require(len(chosen)*len(words)>=len(unseen)*len(kept))
                total.update(chosen)
                unseen-=b
                m+=1
            require(total==Counter(words))
            trial.append(dict(alphabet=alphabet,n=n,mask=mask,size=len(kept),words=len(words),translates=m))
    write(out/"cover_check.csv",trial)
    return len(trial)


def run(out):
    return dict(planes=plane_counts(out),supports=tight_check(out),lift_cells=grid_check(out),
                covers=cover_check(out))
