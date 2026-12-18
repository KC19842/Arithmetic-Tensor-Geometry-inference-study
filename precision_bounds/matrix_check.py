"""Exact checks of the two divisibility arguments on finite matrices.

Uses all minors for the determinantal divisors and a separate bordered matrix
for the rational identity. Never solves for the large trace tensors.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
from math import isqrt
from random import Random
from limits import save


def ord2(n):
    if not n:
        raise ValueError("ord2 needs a nonzero integer")
    return (n&-n).bit_length()-1


@lru_cache(None)
def subsets(n,k):
    return tuple(combinations(range(n),k))


def det(a):
    # Fraction-free elimination with exact divisions.
    n=len(a)
    if not n:
        return 1
    if n==1:
        return a[0][0]
    if n==2:
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    m=[list(r) for r in a]
    prev=sgn=1
    for j in range(n-1):
        if not m[j][j]:
            u=next((i for i in range(j+1,n) if m[i][j]),None)
            if u is None:
                return 0
            m[j],m[u]=m[u],m[j]
            sgn=-sgn
        v=m[j][j]
        for row in m[j+1:]:
            for k in range(j+1,n):
                z=v*row[k]-row[j]*m[j][k]
                assert z%prev==0
                row[k]=z//prev
        prev=v
    return sgn*m[-1][-1]


def minor(a,I,J):
    return det([[a[i][j] for j in J] for i in I])


def spectrum(a):
    """2-adic exponents of nonzero Smith entries from successive minors."""
    last=0
    vals=[]
    n=len(a)
    for k in range(1,n+1):
        v=min((ord2(x) for I in subsets(n,k) for J in subsets(n,k)
               if (x:=minor(a,I,J))),default=None)
        if v is None:
            break
        vals.append(v-last)
        last=v
    assert vals==sorted(vals) and all(t>=0 for t in vals)
    return vals


def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def bordered(B,R2,I,J):
    # [[B, columns of R^2],[-coordinate rows, 0]]. For this product R^2
    # commutes with B, so the lower Schur complement is C[I,J].
    n=len(B)
    m=[row+[r[j] for j in J] for row,r in zip(B,R2)]
    m.extend([[-int(i==j) for j in range(n)]+[0]*len(J) for i in I])
    return det(m)


def other_border(B,s,I,J):
    # A second Schur complement uses no entries of R^2.
    n=len(B)
    top=[row+[s*int(i==j) for j in J] for i,row in enumerate(B)]
    bottom=[[s*int(i==j) for j in range(n)]+[2*s*int(i==j)-B[i][j] for j in J] for i in I]
    return (-1)**len(I)*det(top+bottom)


def restrict(B,k,s,b,q):
    # Locate the highest order with a nonzero principal-minor sum.
    n=len(B)
    full_rank=sum(x<b+q for x in spectrum(B))
    for p in range(n-1,-1,-1):
        choices=[(minor(B,I,I),I) for I in subsets(n,p)]
        if sum(z for z,_ in choices):
            I=next(I for z,I in choices if z)
            small=[[B[i][j] for j in I] for i in I]
            assert det(small) and (n-p)*s*s<=k
            assert sum(x<b+q for x in spectrum(small))<=full_rank
            return p
    raise ArithmeticError("No nonzero characteristic coefficient")


def upper(k,u,d,s):
    # |det(B)*minor(C)| <= (k/u)^u (s+sqrt(k/(d-u)))^(d-u).
    # Round the radical up on a dyadic grid to keep this check integral.
    a,b=(k**u,u**u) if u else (1,1)
    n=d-u
    if n:
        z=1<<64
        t=isqrt((k*z*z)//n)
        if n*t*t<k*z*z:
            t+=1
        assert t*t*n>=k*z*z
        a*=(s*z+t)**n
        b*=z**n
    return a,b


def check(R,q,b,counts):
    d=len(R)
    s=1<<b
    B=[[v+s*int(i==j) for j,v in enumerate(row)] for i,row in enumerate(R)]
    counts["tested"]+=1
    z=det(B)
    k=sum(v*v for row in R for v in row)
    if not z:
        counts["singular"]+=1
        counts["verified_restrictions"]+=int(restrict(B,k,s,b,q)>=0)
        return
    vals=spectrum(B)
    assert len(vals)==d and sum(vals)==ord2(z)
    r=sum(v<b+q for v in vals)
    counts["eligible"]+=1
    counts["below_half"]+=2*r<d
    counts["at_half"]+=2*r==d
    counts["rank_reduction"]+=r<d
    t=len(spectrum(R))
    R2=multiply(R,R)
    zs=spectrum(R2)
    u=len(zs)
    assert t>=d-r and u>=2*t-d
    assert sum(zs)>=q*(u-t+d-r)
    counts["square_checks"]+=1
    # Count truncated exponents at each intermediate threshold.
    for j in range(1,b-q+1):
        assert sum(e<j for e in vals)<=u+sum(2*b-e<j for e in vals)
        counts["thresholds"]+=1
    power=(b+q)*(d-r)+(b-q)*(r-u)
    truncated=sum(min(e,2*b) for e in vals)
    assert truncated>=power
    num,den=upper(k,u,d,s)
    cap=0
    nonzero=0
    minimum=None
    for I in subsets(d,u):
        for J in subsets(d,u):
            # Directly evaluate the integer bordered determinant.
            m=bordered(B,R2,I,J)
            assert m==other_border(B,s,I,J)
            counts["minors"]+=1
            if m:
                nonzero+=1
                norm=abs(m)
                cap=max(cap,norm)
                v=ord2(m)
                minimum=v if minimum is None else min(v,minimum)
                assert v>=truncated and norm*den<=num
    assert nonzero and minimum>=power
    counts["nonzero"]+=nonzero
    counts["sharp_valuation"]+=minimum==power
    counts["positive_power"]+=power>0
    counts["sharp_positive"]+=minimum==power and power>0
    counts["nonzero_squared"]+=u>0
    counts["nontrivial_sharp"]+=minimum==power and power>0 and u>0 and r<d
    assert cap>0


def all_small(d):
    for e in product((-1,0,1),repeat=d*d):
        yield [list(e[i:i+d]) for i in range(0,len(e),d)]


def random_cases(d,count,q,b):
    rng=Random(81293+500*d+10*q+b)
    for i in range(count):
        n=(1,2,3,4,8)[i%5]
        yield [[rng.randint(-n,n) if rng.randrange(4) else 0 for _ in range(d)] for _ in range(d)]


def grouped(blocks,q,b):
    d=sum(blocks)
    R=[[0]*d for i in range(d)]
    offset=0
    for n in blocks:
        for i,j in combinations(range(offset,offset+n),2):
            R[i][j]=1<<(b-q*(j-i))
        offset+=n
    return R


def run(out):
    rows=[]
    def group(kind,d,q,b,seq):
        stats=Counter({k:0 for k in ("tested","singular","verified_restrictions","eligible","below_half","at_half",
            "rank_reduction","square_checks","thresholds","minors","nonzero","sharp_valuation",
            "positive_power","sharp_positive","nonzero_squared","nontrivial_sharp")})
        for R in seq:
            check(R,q,b,stats)
        rows.append(dict(kind=kind,d=d,q=q,b=b,**stats))
    for q,b in ((1,1),(1,2),(2,3)):
        group("ternary",3,q,b,all_small(3))
    for q,b in ((1,2),(2,3),(2,4),(3,4),(3,5),(4,7)):
        group("random",4,q,b,random_cases(4,180,q,b))
    for q in (1,2,3,5,13,26):
        for sizes in ((3,),(2,3),(2,2,3)):
            group("groups",sum(sizes),q,2*q,[grouped(sizes,q,2*q)])
    save(out/"matrix_checks.csv",rows)
    total={k:sum(r[k] for r in rows) for k in list(rows[0])[4:]}
    assert total["below_half"]>=18 and total["nontrivial_sharp"]>0
    assert total["verified_restrictions"]==total["singular"]
    return total
