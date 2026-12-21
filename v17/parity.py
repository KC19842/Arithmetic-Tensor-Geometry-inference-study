"""Use a remote parity projection and cover the private seed separately."""
from fractions import Fraction as F
from itertools import product
from math import comb
from certify import check,widths,lg,h,Q,table,print_up
from fibres import B_CAP,selector,ceilings
from refine import B,SEED_WIDTH,SEED_CAP,SEEDS,seed_counts

COUNTS=(21299,13762,21299)
RHO=F(7,8)/widths(-7,7)[0]
CAP=F(573,1000)


def bound(n,c,i,d,thin,counts):
    """Check complete or sparse constraints on the parity word."""
    check(n==c+i+d and i+d<=n//2)
    q1,q2=counts
    keep=comb(n,c)*comb(n-c,i)*21299**(c+d)*13762**i
    # Thin case pays one extra bit on the cover, as at least half of K are isolated.
    m=ceilings((16*n+1)<<(16*n+int(thin)),keep)
    seed=ceilings((34*n+1)<<(32*(i+d)),q1**i*q2**d)
    full=ceilings((96784*n+1)<<(32*(i+d)),q1**i*q2**d)
    tests=min(n,1+selector(n,i+d)) if thin else n
    value=(CAP*tests+B_CAP*m+SEED_CAP*seed)/n
    safe=(CAP*tests+B_CAP*m+SEED_CAP*full)/n
    return dict(mode="subset" if thin else "all",n=n,clean=c,single=i,double=d,
                parity_bits=tests,high_bits=m,seed_bits=seed,full_union_seed_bits=full,
                bound=str(value),loss_up=print_up(value),full_union_up=print_up(safe))


def rate(c,i,d,thin,counts):
    freq=tuple(F(z,c+i+d) for z in (c,i,d))
    a=sum(x*lg(x*65536/m) for x,m in zip(freq,COUNTS,strict=True))
    b=sum(x*lg(F(SEEDS,k)) for x,k in zip(freq[1:],counts,strict=True))
    cost=B*a+SEED_WIDTH*b+RHO*(h(1-freq[0]) if thin else 1)
    return dict(clean=c,single=i,double=d,denominator=c+i+d,loss_up=print_up(cost))


def local():
    """All one-bit words, including all disagreements at unselected positions."""
    sites=range(4)
    tests=0
    for u,v in product((0,1),repeat=2):
        target=(u,v,u,v)
        for j in sites:
            for offset in (0,1):
                bad=tuple(x^(idx==j) for idx,x in enumerate(target))
                for x in product((0,1),repeat=4):
                    # The zero-offset row is clean, an admitted error has an odd offset.
                    sign=1
                    for a in x:
                        sign*=1-2*a
                    raw=Q*int(x==target)+offset*int(x==bad)+Q**2*(2**79+3*sum(x)-197)
                    val,rem=divmod((1+sign)*raw,2*Q)
                    check(rem==0 and val%2==int(x==target))
                    tests+=1
    return tests


def parity(mask,value):
    return (mask&value).bit_count()&1


def enumerate_small():
    """Enumerate parity maps and all possible pass/fail words on a small tensor power."""
    stats=[]
    for n,k,l in ((3,1,2),(4,1,3),(5,2,4)):
        words=range(1<<n)
        ball=[w for w in words if w.bit_count()<=k]
        active=[w for w in ball if w.bit_count()==k]
        # The five-copy case uses all one-dimensional kernels, rather than all matrices.
        if n<5:
            def spaces():
                for masks in product(words,repeat=l):
                    yield [x for x in words if all(not parity(b,x) for b in masks)]
        else:
            def spaces():
                for w in range(1,1<<n):
                    yield [0,w]
        total=good=kept=missed=conflicts=0
        for kernel in spaces():
            nonzero=set(kernel)-{0}
            for a in active:
                total+=1
                unique=all((a^s) not in ball for s in nonzero)
                check(unique==all((s&~a).bit_count()>(a&s).bit_count() for s in nonzero))
                if not unique:
                    missed+=1
                    continue
                good+=1
                for s in nonzero:
                    dirty=(s&a).bit_count()
                    lifts=(s&~a).bit_count()
                    check(lifts>dirty and Q**(lifts-dirty)%2==0)
                    kept+=1
                    conflicts+=int(dirty>0)
        # For matrices, union bound gives at least 1-(|ball|-1)/2^l isolated pairs.
        if n<5:
            check(good*(1<<l)>=total*((1<<l)-(len(ball)-1)))
        check(good>0 and missed>0 and kept>0)
        stats.append(dict(n=n,k=k,test_bits=l,systems="all_matrices" if n<5 else "all_line_kernels",
                          pairs=total,isolated=good,discarded=missed,passing_nonzero=kept,
                          passing_with_active_flips=conflicts))
    return stats


def dense():
    """One explicit nontrivial projection, implemented as products of four local signs."""
    # Test parity of 0+1, and 1+2. The only nonzero passing word is 111.
    checks=0
    masks=(3,6)
    for cells in product(range(16),repeat=3):
        local=[sum(((x>>j)&1)<<i for i,x in enumerate(cells)) for j in range(4)]
        word=local[0]^local[1]^local[2]^local[3]
        total=0
        for flag in range(4):
            z=(masks[0] if flag&1 else 0)^(masks[1] if flag&2 else 0)
            term=1
            for site in local:
                term*=1-2*parity(site,z)
            total+=term
        check(total==4*int(word in (0,7)))
        for k in range(3):
            value=total
            for i,x in enumerate(cells):
                # Correct local word is 0000. One active position has two admitted errors.
                entry=Q*int(x==0)+int(i==k and x in (1,2))+Q**2*((-1)**x*(i+3+2**97))
                value*=entry
            out,rem=divmod(value,4*Q**3)
            check(rem==0 and (out&1)==int(cells==(0,0,0)))
            checks+=1
    # A single equality test on positions 0 and 1 admits word 011. One numerical
    # error plus one lift at equality can survive as odd after division.
    weak=1*Q**2*Q
    check(parity(3,3)==0 and weak//Q**3==1)
    return checks


def run(out):
    check(RHO<CAP)
    counts=seed_counts(2)
    check(counts==(2155905153,1077952632))
    cases=[(150,84,34,32),(200,112,45,43),(400,224,90,86),
           (1000,560,225,215),(5000,2803,1123,1074),(10000,5605,2246,2149)]
    sparse=[(200,130,36,34),(400,259,72,69),(1000,650,179,171),
            (5000,3248,895,857),(10000,6496,1791,1713)]
    rows=[bound(*args,False,counts) for args in cases]+[bound(*args,True,counts) for args in sparse]
    table(out/"parity_cover.csv",rows)
    main=[r for r in rows if r["n"]==5000]
    check([F(r["bound"]) for r in main]==[F(13243002,10**7),F(13088452,10**7)])
    stats=enumerate_small()
    table(out/"parity_projection.csv",stats)
    return dict(single_seeds=counts[0],double_seeds=counts[1],local_entries=local(),
                dense_power_cells=dense(),full=main[0],subset=main[1],
                all_positions_limit=rate(56055,22456,21489,False,counts),
                subset_limit=rate(64961,17905,17134,True,counts),
                arbitrary_lifts=True,applied_to_unrestricted_panel=False)
