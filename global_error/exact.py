"""Independent integer and finite linear algebra checks for two-label prices."""
from functools import lru_cache
from itertools import combinations, permutations, product
from independent import read


def floor_root(x,n):
    lo = 0
    hi = 1 << ((x.bit_length()+n-1)//n)
    while hi-lo>1:
        mid = (lo+hi)//2
        if mid**n <= x:
            lo = mid
        else:
            hi = mid
    assert lo**n <= x < (lo+1)**n
    return lo


@lru_cache(None)
def integer_box(d,K,W,L):
    # Enclose 2^J, not J. Exponentiation and roots use integers only.
    if L==0 or W==L:
        return (d**W if L==0 else (d*d-K)**W,)*2+(1,)
    n = 1<<42
    scale = n**W
    a,b = (floor_root(m**L*scale,W) for m in (d,d-K))
    low = (d-1)*a+b
    return low**W,(low+d)**W,scale


def sign(a,b):
    l,r,m=a
    x,y,n=b
    if r*n < x*m:
        return -1
    if y*m < l*n:
        return 1
    raise ArithmeticError("Overlapping exponentiated intervals")


def check(out):
    tested = 0
    rows = read(out/"class_pairs.csv")
    for r in rows:
        w,l,u,v = (int(r[k]) for k in ("W1","L1","W2","L2"))
        j = sign(integer_box(2,1,w,l),integer_box(2,1,u,v))
        path = (1<<(w-l))*3**l - (1<<(u-v))*3**v
        g = w+l-u-v
        assert int(r["exact"]) == int(g>0)-int(g<0)
        assert int(r["joint"]) == j
        assert int(r["path"]) == int(path>0)-int(path<0)
        assert int(r["reversal"]) == int(j*g<0)
        assert int(r["opposite"]) == int(j*g<0 and j*path<0)
    choices = read(out/"placements.csv")
    for p,q in zip(choices[::2],choices[1::2],strict=True):
        assert p["name"] == q["name"]
        d,K,L,W = (int(q[k]) for k in ("d","K","C","A"))
        n = int(p["C"])-int(p["A"])
        assert d**n < d**(W+L)
        assert sign((d**n,d**n,1),integer_box(d,K,W,L))==1
        path = d**(W-L)*(d*d-K)**L
        assert (d**n<path) == (p["name"] not in ("distinct","parallel"))
        tested += 1
    return dict(pair_signs=len(rows),examples=tested,root_bits=42)


def edge_check(d,K):
    # Every codimension at most K, including every arrangement of missing
    # positions. Check the claimed majorization and a surviving permutation.
    universe = range(d*d)
    cases = 0
    for r in range(K+1):
        for absent in combinations(universe,r):
            cases += 1
            rows = [sum(i*d+j not in absent for j in range(d)) for i in range(d)]
            worst = [d]*(d-1)+[d-r]
            for j in range(1,d+1):
                assert sum(sorted(rows,reverse=True)[:j]) <= sum(worst[:j])
            assert any(all(i*d+p[i] not in absent for i in range(d))
                       for p in permutations(range(d)))
    return cases


def determinant(A):
    """Leibniz formula for a batch of 3 by 3 and 4 by 4 integer matrices."""
    import numpy as np
    n = A.shape[1]
    v = np.zeros(len(A),dtype=np.int64)
    for p in permutations(range(n)):
        odd = sum(p[i]>p[j] for i,j in combinations(range(n),2))%2
        v += (-1)**odd*np.prod(A[:,range(n),p],axis=1)
    return v


def lifts(out):
    # All binary-valued wrap matrices B and R either 0 or one signed unit.
    # det(I+4B) is odd. A rank-one update drops rank by at most one.
    import numpy as np
    from io_utils import save
    n=4
    masks = np.arange(1<<16,dtype=np.int64)
    A = np.eye(4,dtype=np.int64)[None,:,:]+4*((masks[:,None]>>np.arange(16))&1).reshape(-1,n,n)
    det = determinant(A)
    assert np.all(det%2 == 1)
    # cofactor[i,j] = adjugate[j,i].
    cof = np.empty_like(A)
    for i,j in product(range(n),repeat=2):
        cof[:,i,j] = (-1)**(i+j)*determinant(np.delete(np.delete(A,i,axis=1),j,axis=2))
    assert np.array_equal(A@cof.transpose(0,2,1),det[:,None,None]*np.eye(4,dtype=np.int64))
    rows = [dict(row=-1,column=-1,step=0,wraps=len(A),rank4=len(A),rank3_product=0,rank3_other=0)]
    product_cases=other_cases=0
    for i,j,s in product(range(n),range(n),(-1,1)):
        drop = 4*det+s*cof[:,i,j] == 0
        count = int(drop.sum())
        if i==j:
            assert count==0
        # Independently verify each zero determinant using the updated matrix.
        if count:
            test = 4*A[drop]
            test[:,i,j] += s
            assert not np.any(determinant(test))
        # The right kernel vector is the ith column of the adjugate.
        a,b,c,d = cof[drop,i,:].T
        good = int((a*d==b*c).sum())
        product_cases += good
        other_cases += count-good
        rows.append(dict(row=i,column=j,step=s,wraps=len(A),rank4=len(A)-count,
                         rank3_product=good,rank3_other=count-good))
    assert product_cases and other_cases
    save(out/"finite_lifts.csv",rows)
    return dict(matrices=len(A)*len(rows),rank3_product=product_cases,rank3_other=other_cases,
                rank4=len(A)*len(rows)-product_cases-other_cases)


def matrices(out):
    from io_utils import save
    data = []
    for d in range(2,6):
        for k in range(1,d):
            count = edge_check(d,k)
            data.append(dict(d=d,K=k,coordinate_patterns=count))
    save(out/"edge_checks.csv",data)
    return dict(lifts=lifts(out), patterns=sum(r["coordinate_patterns"] for r in data))
