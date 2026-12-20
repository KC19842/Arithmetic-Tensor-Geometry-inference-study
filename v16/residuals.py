"""Finite witnesses, polynomial filters, and exact local/remote controls."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
from evidence import require,write

Q=1<<26
EPS=F(1,Q*Q-1)
FLOOR=(2-EPS)/6


def obstruction(out):
    rows=[]
    for m in (3,4,8,16,32,64,128,256,512,1024,2048,4096,65536):
        # n0=n2 guarantees exact total energy, including for powers of two.
        u=(m+1)//3
        v=m-2*u
        counts=[u,v,u]
        cdf=[sum(counts[:L]) for L in (1,2,3)]
        efficiency=max(F(c,L) for L,c in enumerate(cdf,1))/m
        require(v+2*u==m and max(counts)-min(counts)<=1)
        # Explicit one common label of size m. No decoder rounding ambiguity.
        placed=0
        for a in range(m):
            bad=[] if a<u else [(a+1)%m] if a<u+v else [(a+1)%m,(a+2)%m]
            require(a not in bad and len(set(bad))==len(bad))
            for j in [a,*bad]:
                t=Q*int(a==j)+int(a!=j)+Q*Q*((1<<150)+a-j)
                require(round(F(t,Q))%Q==int(a==j))
            placed+=len(bad)
        require(placed==m)
        rows.append(dict(M=m,n0=u,n1=v,n2=u,energy=placed,L1=str(F(u,m)),L2=str(F(u+v,2*m)),
                         L3="1/3",best=str(efficiency),below=int(8*efficiency**2<1)))
    write(out/"count_obstruction.csv",rows)
    # Exact minimax for counts at manageable M. Optional d>=3 rows cost at least 3.
    table=[]
    for m in range(1,101):
        best=None
        minimizers=0
        for n3 in range(m//3+1):
            for n2 in range((m-3*n3)//2+1):
                # With n3,n2 fixed, maximize n1 to minimize the first objective.
                n1=m-3*n3-2*n2
                n0=m-n1-n2-n3
                val=max(6*n0,3*(n0+n1),2*(m-n3))
                if best is None or val<best:
                    best=val
                    example=(n0,n1,n2,n3)
                    minimizers=0
                if val==best:
                    minimizers+=1
        require(best>=2*m)
        table.append(dict(M=m,efficiency=str(F(best,6*m)),example=" ".join(map(str,example)),
                          extremal_pairs=minimizers))
    write(out/"count_minimax.csv",table)
    return dict(minimax_M=len(table),examples=len(rows))


def valuations(i):
    return (abs(i)&-abs(i)).bit_length()-1


def add(f,g,k=1):
    c=Counter(f)
    for i,t in g.items():
        c[i]+=k*t
    return {i:t for i,t in c.items() if t}


def times(f,g):
    c=Counter()
    for i,a in f.items():
        for j,b in g.items():
            c[i+j]+=a*b
    return {i:t for i,t in c.items() if t}


def shift(f,k):
    return {i+k:a for i,a in f.items()}


def mask_coeffs(bad,L):
    # Coefficients in z of product(z-t^b), padded to a common number of terms.
    coeff=[{0:1}]
    for b in bad:
        coeff=[add(a,shift(g,b),-1) for a,g in zip([{}]+coeff,coeff+[{}])]
    require(len(coeff)<=L)
    return coeff+[{}]*(L-len(coeff))


def multiply_at(z,k,x):
    total={}
    for j,p in enumerate(z):
        total=add(total,shift(p,j*k),x)
    return total


def filter_check(out):
    rng=Random(163540)
    counts=Counter()
    patterns=[]
    # Two readers share the first bit. Third has a private bit, so include
    # inconsistent words and true remote alternatives in every test grid.
    words=list(product((0,1),repeat=3))
    code={w:sum(x<<i for i,x in enumerate(w)) for w in words}
    for u,v in product((0,1),repeat=2):
        y=(u,u,v)
        for d in range(4):
            for b in combinations([x for x in words if x!=y],d):
                r=mask_coeffs([code[x] for x in b],d+1)
                basis=multiply_at(r,code[y],1)
                k=min(basis)
                require(k==sum(min(code[y],code[x]) for x in b) and abs(basis[k])==1)
                for diagonal in (1-Q,-1,0,1,Q-1):
                    div=1<<valuations(Q+diagonal)
                    for x in words:
                        e=diagonal if x==y else rng.choice((-2,-1,1,2)) if x in b else 0
                        lift=rng.choice((-1,1))*rng.getrandbits(512)
                        t=Q*int(x==y)+e+Q*Q*lift
                        # Each remote site contributes only its own exponent.
                        val={}
                        for j,coeff in enumerate(r):
                            q=sum(j*(letter<<i) for i,letter in enumerate(x))
                            val=add(val,shift(coeff,q),t)
                        require(all(a%div==0 for a in val.values()))
                        require((val.get(k,0)//div)%2==int(x==y))
                        if x in b:
                            require(not val)
                        odd={p for p,a in val.items() if a//div%2}
                        require(odd==({p for p,a in basis.items() if a%2} if x==y else set()))
                        counts[d]+=1
                patterns.append((r,y,b,k))
    # Check the coefficient chosen after taking powers. One polynomial parameter
    # across all copies means the degree, not the number of monomials, matters.
    for n in (2,3,5,10,21):
        for _ in range(50):
            f={0:1}
            degree=0
            for r,y,b,k in rng.choices(patterns,k=n):
                f=times(f,multiply_at(r,code[y],1))
                degree+=k
            require(min(f)==degree and abs(f[degree])==1 and max(f)<=n*3*7)
    write(out/"polynomial_check.csv",[dict(d=d,cells=a) for d,a in sorted(counts.items())])
    return dict(patterns=len(patterns),cells=sum(counts.values()),products=250)


def parity(out):
    # Two duplicated bits at remote sites (0,1) and (1,2). A word has
    # coordinates (b0, b1, c1, c2) and syndrome in F2^2.
    words=list(product((0,1),repeat=4))
    def sign(w,h):
        a,b,c,d=w
        return (-1)**(a*h[0])*(-1)**(b*h[0]+c*h[1])*(-1)**(d*h[1])
    def tag(w):
        a,b,c,d=w
        return a^b,c^d
    H=list(product((0,1),repeat=2))
    require(all(sign(w,h)==1 for w in words if tag(w)==(0,0) for h in H))
    wrong=[w for w in words if tag(w)!=(0,0)]
    counts=Counter()
    for d in (0,1,2,3):
        for b in combinations(wrong,d):
            success=sum(all(sign(x,h)==-1 for x in b) for h in H)
            if d<=2:
                require(2**d*success>=len(H))
            counts[d,success]+=1
    # Three dependent nonzero syndromes can make the binary test impossible.
    require(counts[3,0]>0)
    rows=[dict(errors=d,probability=str(F(k,len(H))),examples=n) for (d,k),n in sorted(counts.items())]
    write(out/"parity_check.csv",rows)
    return dict(sets=sum(counts.values()),no_three_bound=counts[3,0])


def run(out):
    return dict(polynomial=filter_check(out),parity=parity(out),counts=obstruction(out))
