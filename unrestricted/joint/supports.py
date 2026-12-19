"""Finite support-level tests of the joint coding theorem."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product, permutations
from math import prod


def key(edges):
    return " ".join(map(str,edges))


def touches(edges,S):
    return sum(bool(k&S) for k in edges)


def crosses(edges,S):
    return sum(bool(k&S and k&~S) for k in edges)


def check(n,old,new):
    """Necessary conditions for support inclusion. A count is not a realizability claim."""
    full=(1<<n)-1
    d=[touches(new,S)-touches(old,S) for S in range(1<<n)]
    if any(v not in (0,1) for v in d):
        return "range",0
    if any(d[S] and not d[S|1<<j] for S in range(1<<n) for j in range(n)):
        return "monotonicity",0
    # Split any old bit across incompatible functions of the new variables.
    # Search all splits allowed by the d(two sites) test.
    splits=0
    for edge in old:
        for a in range(1,edge):
            b=a^edge
            if a&b or a>b:
                continue
            if any(not d[(1<<i)|(1<<j)] for i in range(n) if a>>i&1
                   for j in range(n) if b>>j&1):
                continue
            splits+=1
            for S in range(1<<n):
                gain=crosses(old,S)-crosses(new,S)
                bound=crosses((edge,),S)-crosses((a,b),S)
                assert gain==1-d[S]-d[full^S]
                assert gain<=bound
    if splits:
        return "dominated",splits
    return "no_split",0


@lru_cache(None)
def supports(n,m):
    result=defaultdict(list)
    for edges in combinations_with_replacement(range(1,1<<n),m):
        degrees=tuple(touches(edges,1<<i) for i in range(n))
        if min(degrees)>0:
            result[degrees].append(edges)
    return result


def wordset(n,edges):
    # Independent Boolean letters, indexed locally by their occurrences.
    coords=[[j for j,k in enumerate(edges) if k>>i&1] for i in range(n)]
    return {tuple(sum(((x>>j)&1)<<b for b,j in enumerate(L)) for L in coords)
            for x in range(1<<len(edges))}


def permutation_test(n,old,new,degrees,kind):
    small=wordset(n,old)
    expanded=wordset(n,new)
    # Try every local alphabet permutation, including nonunique witnesses.
    count=success=0
    for P in product(*(permutations(range(1<<d)) for d in degrees)):
        count+=1
        if all(tuple(p[i] for p,i in zip(P,x)) in expanded for x in small):
            assert kind=="dominated"
            success+=1
    return count,success


def nonlinear():
    # Three original bits at every site. Split the first bit A | BC,
    # and hold B and C permutations fixed. At A exhaust all 8! permutations.
    old={(x,x,x) for x in range(8)}
    large={(x,y,y) for x in range(8) for y in range(8) if x//2==y//2}
    ok=nonlinear=0
    for p in permutations(range(8)):
        if {(p[x],y,z) for x,y,z in old}<=large:
            ok+=1
            nonlinear+=int(any(p[x]^p[y]^p[0]!=p[x^y] for x in range(8) for y in range(8)))
    assert (ok,nonlinear)==(16,8)
    return dict(permutations=40320,inclusions=ok,nonlinear_maps=nonlinear)


def run():
    tables=[]
    witness=[]
    for n,m in ((2,1),(3,1),(3,2),(4,2),(3,3),(4,3),(5,2)):
        totals=Counter(tested=0,range=0,monotonicity=0,no_split=0,dominated=0,splits=0,
                       relabelings=0,inclusions=0)
        for d,orig in supports(n,m).items():
            for old,new in product(orig,supports(n,m+1).get(d,())):
                kind,s=check(n,old,new)
                totals.update([kind,"tested"])
                totals["splits"]+=s
                if n<=3 and m<=2:
                    k,r=permutation_test(n,old,new,d,kind)
                    totals["relabelings"]+=k
                    totals["inclusions"]+=r
                    witness.append(dict(sites=n,bits=m,old=key(old),new=key(new),kind=kind,
                                        tested=k,inclusions=r))
        assert totals["tested"]==sum(totals[k] for k in ("range","monotonicity","no_split","dominated"))
        tables.append(dict(sites=n,bits=m,**totals))
    return tables,witness,nonlinear()


if __name__=="__main__":
    print(run()[0])
