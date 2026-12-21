"""Small exact tensors. Enumerate selector contractions, coefficients and XOR first hits."""
from collections import Counter
from fractions import Fraction as F
from itertools import product,combinations
from math import prod
from certify import Q,check,table

WORDS=tuple(product(range(2),repeat=2))
# A common reader and two binary remote sites. The exponents have disjoint ranges.
def code(z):
    return z[0],2+z[1]


def value(word,t):
    a,b=code(word)
    return t**a+t**b


def polynomial(word,bad):
    result=Counter(code(word))
    result.subtract(code(bad))
    return {i:c for i,c in result.items() if c}


def multiply(p,q):
    terms=Counter()
    for i,ci in p.items():
        for j,cj in q.items():
            terms[i+j]+=ci*cj
    return {i:c for i,c in terms.items() if c}


def interpolation(xs):
    # Coefficient vectors for each Lagrange basis polynomial.
    q=[]
    for t in xs:
        p={0:F(1)}
        for u in xs:
            if u!=t:
                p=multiply(p,{1:F(1,t-u),0:F(-u,t-u)})
        q.append(p)
    return q


def factors(y,b,x,err,lift,noise=1):
    d=Q+err
    cut=d&-d
    check(1<=cut<=Q)
    amount=d*int(x==y)+noise*int(x==b)+Q**2*lift
    multiplier={0:1} if b is None else polynomial(x,b)
    check(all((v*amount)%cut==0 for v in multiplier.values()))
    return {i:v*amount//cut for i,v in multiplier.items()}


def one_site_pair():
    tally=0
    for y in WORDS:
        for bad in [None,*[w for w in WORDS if w!=y]]:
            for x,err,lift,noise in product(WORDS,(1-Q,-Q//2,-1,0,1,Q//2,Q-1),
                                             (0,1,-1,2**351+13,-2**509+7),(-3,-1,1,2)):
                out=factors(y,bad,x,err,lift,noise)
                check(any(v&1 for v in out.values())==(x==y))
                tally+=1
    # Intentional failures if we remove visibility or reuse the two exponent ranges.
    check((0,0)[0]==(0,1)[0])
    check(Counter((0,1))==Counter((1,0)) and polynomial((0,1),(1,0)))
    return tally


def terms(bads):
    n=len(bads)
    active={j for j,b in enumerate(bads) if b is not None}
    # Independent index labels on A-left and A-right, then a test at A.
    for j in range(len(active)+1):
        for k in range(len(active)-j+1):
            for a,b in product(combinations(range(n),j),combinations(range(n),k)):
                if set(a)&set(b) or not (set(a)|set(b))<=active:
                    continue
                yield a,b,tuple(active-set(a)-set(b))


def power(n):
    experiments=cells=0
    m=n//2
    xs=range(1,3*m+2)
    basis=interpolation(xs)
    for active in combinations(range(n),m):
        for delta in product(((1,0),(0,1),(1,1)),repeat=m):
            for shift in range(2):
                ys=[WORDS[(i+shift)%4] for i in range(n)]
                bads=[None]*n
                for i,z in zip(active,delta,strict=True):
                    bads[i]=tuple(a^b for a,b in zip(z,ys[i],strict=True))
                rows=list(terms(bads))
                check(len(rows)==3**m)
                target={0:1}
                for i in active:
                    target=multiply(target,polynomial(ys[i],bads[i]))
                degree=min(i for i,v in target.items() if v%2)
                weights=[p.get(degree,F()) for p in basis]
                experiments+=1
                for word in product(WORDS,repeat=n):
                    scalar=1
                    for i,x in enumerate(word):
                        lift=(-1)**i*(1+(1<<(i+28))+WORDS.index(x))
                        scalar*=Q*int(x==ys[i])+int(x==bads[i])+Q**2*lift
                    mask=[]
                    for t in xs:
                        # A alone evaluates the scalar on the complement of the two subsets.
                        total=sum(prod(-value(bads[i],t) for i in other)
                                  *t**sum(word[i][0] for i in left)
                                  *t**sum(2+word[i][1] for i in right)
                                  for left,right,other in rows)
                        check(total==prod(value(word[i],t)-value(bads[i],t) for i in active))
                        mask.append(total)
                    coeff=sum(w*v for w,v in zip(weights,mask,strict=True))*F(scalar,Q**n)
                    check(coeff.denominator==1 and coeff.numerator%2==int(list(word)==ys))
                    cells+=1
    return dict(n=n,k=m,rows=experiments,checked_cells=cells,
                subset_pairs_per_row=len(rows),evaluations=len(xs))


def first_hits():
    """Two-bit toy sectors, exactly one active slot. Verify full restored diagonal."""
    n=2
    alphabet=tuple(product(range(4),repeat=n))
    combine=lambda x,y:tuple(a^b for a,b in zip(x,y,strict=True))
    kept={s for s in alphabet if s.count(2)==1}
    pending=set(alphabet)
    shifts=[]
    first={}
    while pending:
        u=max(alphabet,key=lambda t:sum(combine(s,t) in kept for s in pending))
        shifts.append(u)
        for s in tuple(pending):
            if combine(s,u) in kept:
                first[s]=u
                pending.remove(s)
    duplicate=sum(sum(combine(s,t) in kept for t in shifts)>1 for s in alphabet)
    cells=0
    for x,y in product(alphabet,repeat=2):
        candidates=Counter()
        for t in shifts:
            raw=combine(y,t)
            if combine(x,raw) in kept and first[combine(x,y)]==t:
                # Correct copies at two readers are translated by the same XOR shift.
                candidates[x,combine(raw,t),x,combine(raw,t)]+=1
        check(candidates==Counter({(x,y,x,y):1}))
        cells+=1
    check(cells==256 and duplicate>0)
    return dict(toy_assignments=cells,shifts=len(shifts),overlapping_sectors=duplicate)


def run(out):
    result=one_site_pair()
    checks=[power(n) for n in (2,3,4)]
    table(out/"power_tests.csv",checks)
    return dict(single_cells=result,power_cells=sum(r["checked_cells"] for r in checks),
                covers=first_hits(),negative_controls=["unseen error","colliding exponent ranges"])
