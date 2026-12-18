"""Exact controls for the two-label example, union of bases and distributed tags."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb,isqrt
from prices13 import Q,V,LOST,UNIT,physical,micro,save


def small(out):
    # Every active cell of the selected identity uses the same 2x2
    # reciprocal pair or a zero between different pairs.
    s=Q
    mat=((s,s*Q),(1,s))
    assert mat[0][0]*mat[1][1]==mat[1][0]*mat[0][1]
    assert F(1,2*s*s)<V
    checks=0
    for i,j in product(range(16),repeat=2):
        z=tuple((sum(a*b for a,b in zip(row,(i,j)))+s//2)//s%Q for row in mat)
        assert z==(i,j)
        checks+=1
    results=[]
    counts=[]
    for m in (1,2):
        # D even, union covers all columns. The extra delta term disappears.
        D=16**m
        assert D*LOST<1 and D*V<1
        # For the single consumer matrix, even the elementary determinant
        # excludes rank D/2 - 1: the exponent deficit is at least 52.
        assert F(3*D,2*(Q-1)) < 52
        plans=[]
        for n in (2,4,8):
            for y in combinations_with_replacement(range(8//n,8,16//n),m):
                widths=[physical(16,v) for v in y]
                w=tuple(4*sum(p[k] for p in widths) for k in (0,1))
                joint=tuple(w[k]-widths[-1][1-k] for k in (0,1))
                plans.append((n,y,w,joint))
        total=0
        for left,right in combinations(plans,2):
            if left[2][0]>right[2][1]:
                left,right=right,left
            assert left[2][1]<right[2][0]
            if right[3][1]<left[3][0]:
                a,b=micro((right[2][0]-left[2][1],right[2][1]-left[2][0]))
                c,d=micro((right[3][0]-left[3][1],right[3][1]-left[3][0]))
                results.append(dict(labels=m,left_warps=left[0],left_y16=" ".join(map(str,left[1])),
                    right_warps=right[0],right_y16=" ".join(map(str,right[1])),
                    before_lo=a,before_hi=b,after_lo=c,after_hi=d))
                total+=1
            else:
                assert left[3][1]<right[3][0]
        counts.append(dict(labels=m,placements=len(plans),comparisons=comb(len(plans),2),changes=total))
    save(out/"toy.csv",results)
    save(out/"toy_counts.csv",counts)
    return dict(placements=counts,vectors=checks)


def matroid(out):
    # All real 2 x 4 matrices with entries in {-1,0,1}. Evaluate the
    # union maximum by enumeration of disjoint independent column sets.
    indices=[[j for j in range(4) if s>>j&1] for s in range(16)]
    records={}
    for entries in product((-1,0,1),repeat=8):
        v=list(zip(entries[:4],entries[4:]))
        r=[]
        for J in indices:
            if any(v[i][0]*v[j][1]!=v[i][1]*v[j][0] for i,j in combinations(J,2)):
                r.append(2)
            else:
                r.append(int(any(v[j]!=(0,0) for j in J)))
        upper=min(4-len(J)+2*k for k,J in zip(r,indices))
        independent=[i for i,J in enumerate(indices) if r[i]==len(J)]
        counts=[(r[i],r[j]) for i in independent for j in independent if not i&j]
        assert max(a+b for a,b in counts)==upper
        assert max(min(a,b) for a,b in counts)==upper//2
        key=r[-1],upper
        records[key]=records.get(key,0)+1
    save(out/"bases.csv",[dict(rank=r,coverage=k,matrices=n) for (r,k),n in sorted(records.items())])
    return dict(tested=sum(records.values()),covered=records[2,4])


def gf2(vectors):
    basis={}
    for x in vectors:
        while x:
            j=x.bit_length()-1
            if j in basis:
                x^=basis[j]
            else:
                basis[j]=x
                break
    return len(basis)


def probability_lower(n,k):
    # Conditional on t positions with flag one, the second sender supplies
    # a k by t binary matrix. A union bound over nonzero kernel words
    # suffices. The first sender needs at most k of the remaining bits.
    return F(sum(comb(n,t)*((1<<k)-(1<<t)+1)
              for t in range(max(n-k,0),min(k,n)+1)),1<<(n+k))


def tag_checks(out):
    # X1=(c,a), X2=b. The source already holds (c,b if c=0 else a).
    # A single local bit cannot always fill the missing coordinates.
    best=[]
    for j in (0,1):
        ranks=[]
        for f in product(range(2),repeat=(4,2)[j]):
            outputs={(c,a if c else b,f[(2*c+a,b)[j]])
                     for c,a,b in product(range(2),repeat=3)}
            ranks.append(len(outputs))
        best.append(max(ranks))
    assert best==[6,6]
    # First sender sends missing a's in order, up to k. Second sends
    # k parity checks on b. Compute exact ranks for every small matrix.
    exact=[]
    for n,k in ((1,1),(2,1),(3,2),(4,3)):
        ranks=[]
        for columns in product(range(1<<k),repeat=n):
            rank=0
            for mask in range(1<<n):
                t=mask.bit_count()
                h=gf2([v for i,v in enumerate(columns) if mask>>i&1])
                rank+=1<<(n+min(k,n-t)+h)
            ranks.append(rank)
        ideal=8**n
        assert max(ranks)<=ideal and F(sum(ranks),ideal*len(ranks))>=probability_lower(n,k)
        exact.append(dict(length=n,k=k,matrices=len(ranks),ideal=ideal,best=max(ranks),total=sum(ranks)))
    save(out/"tags.csv",exact)
    finite=[]
    for n in (8,16,32,64,128,256,512,1024,2048,4096):
        k=min(n,n//2+1+isqrt(n*(n.bit_length()-1)))
        p=probability_lower(n,k)
        finite.append(dict(length=n,k=k,total_per_copy=str(F(2*k,n)),
                           guaranteed_rank_fraction_ppb=(p*10**9).__floor__()))
    save(out/"tag_bounds.csv",finite)
    return dict(single_tags=best,matrices=sum(a["matrices"] for a in exact))


def run(out):
    return dict(toy=small(out),matroid=matroid(out),tags=tag_checks(out))
