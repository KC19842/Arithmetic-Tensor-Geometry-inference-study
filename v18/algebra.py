"""Exact bivariate filters, branch contractions, interpolation and failed variants."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import prod, comb
from certify import check, Q, table
from finite_tests import interpolation

ONE={(0,0):1}


def add(*args):
    a=Counter()
    for x in args:
        a.update(x)
    return {i:j for i,j in a.items() if j}


def times(a,b):
    res=Counter()
    for (i,j),u in a.items():
        for (l,k),v in b.items():
            res[i+l,j+k]+=u*v
    return {k:v for k,v in res.items() if v}


def neg(a):
    return {k:-v for k,v in a.items()}


def value(a,s,t):
    return sum(v*s**u*t**w for (u,w),v in a.items())


@lru_cache(None)
def features(x):
    g={(sum((1<<j)*v for j,v in enumerate(x)),0):1}
    f={(0,2*j+v):1 for j,v in enumerate(x)}
    return ONE,g,times(g,f)


def coefficients(bad):
    if not bad:
        return ONE,{},{}
    _,u,f=features(bad[0])
    if len(bad)==1:
        return neg(u),ONE,{}
    _,v,g=features(bad[1])
    return add(times(u,g),neg(times(f,v))),add(f,neg(g)),add(v,neg(u))


def evaluate(x,coef):
    return add(*(times(p,f) for p,f in zip(coef,features(x),strict=True)))


def expand(x,coef,s,t):
    g=prod(s**((1<<i)*u) for i,u in enumerate(x))
    return (value(coef[0],s,t)+g*value(coef[1],s,t)
            +sum(g*value(coef[2],s,t)*t**(2*i+u) for i,u in enumerate(x)))


def check_single(sites):
    W=tuple(product((0,1),repeat=sites))
    cells=rows=terms=zeros=0
    for y in W:
        for size in range(3):
            for bad in combinations([x for x in W if x!=y],size):
                rows+=1
                coef=coefficients(bad)
                target=evaluate(y,coef)
                key=min(i for i,v in target.items() if v%2)
                if size==2:
                    # Independent Leibniz expansion with sign from inversion count.
                    matrix=[features(u) for u in (*bad,y)]
                    det={}
                    for z in permutations(range(3)):
                        sign=(-1)**sum(i>j for i,j in combinations(z,2))
                        p={(0,0):sign}
                        for w,j in zip(matrix,z,strict=True):
                            p=times(p,w[j])
                        det=add(det,p)
                    check(det==target)
                    # The three first-variable exponents are distinct pair sums.
                    ex=[next(iter(features(w)[1]))[0] for w in (*bad,y)]
                    check(len({i+j for i,j in combinations(ex,2)})==3)
                for x in W:
                    val=evaluate(x,coef)
                    if x in bad:
                        check(not val)
                        zeros+=1
                    for s,t in ((-2,3),(2,1),(1,-5),(3,2)):
                        check(value(val,s,t)==expand(x,coef,s,t))
                        terms+=1
                    for err,J in product((1-Q,-Q//2,-1,0,1,Q//2,Q-1),
                                         (-2**333+7,-1,0,2**501-3)):
                        divisor=(Q+err)&-(Q+err)
                        num=(Q+err)*int(x==y)+Q**2*J
                        if x in bad:
                            num+=(-1,5)[bad.index(x)]
                        check(all(num*v%divisor==0 for v in val.values()))
                        check((val.get(key,0)*num//divisor)%2==int(x==y))
                        cells+=1
    return dict(sites=sites,words=len(W),rows=rows,exact_zeros=zeros,
                branch_evaluations=terms,scaled_cells=cells)


def terms(n,m,cap):
    # -1 selects the plain option, 0 selects G alone and 1..m select a site.
    for a in product(range(-1,m+1),repeat=n):
        if sum(i>0 for i in a)<=cap:
            yield a


def power():
    W=list(product((0,1),repeat=2))
    y=(W[0],W[3],W[1])
    wrong=((W[1],W[3]),(W[2],),())
    cs=[coefficients(b) for b in wrong]
    p=ONE
    for i in range(3):
        p=times(p,evaluate(y[i],cs[i]))
    key=min(k for k,v in p.items() if v%2)
    # Degrees 2*3+3 in the product code and at most 3 in the additive one.
    grids=(range(1,11),range(1,5))
    ws=[[p.get(k,F(0)) for p in interpolation(g)] for g,k in zip(grids,key,strict=True)]
    nodes=list(terms(3,2,1))
    check(len(nodes)==2**3+3*2*2**2)
    rows=[]
    for i,s in enumerate(grids[0]):
        for j,t in enumerate(grids[1]):
            # The common reader alone uses the row coefficients.
            groups=[]
            for word in nodes:
                c=prod(value(a[0 if u==-1 else 1 if u==0 else 2],s,t)
                       for u,a in zip(word,cs,strict=True))
                if c:
                    groups.append((c,word))
            rows.append((s,t,ws[0][i]*ws[1][j],groups))
    count=0
    for word in product(W,repeat=3):
        target=ONE
        num=den=1
        for i,x in enumerate(word):
            target=times(target,evaluate(x,cs[i]))
            d=Q+(0,-Q//2,3)[i]
            num*=d*int(x==y[i])+int(x in wrong[i])+Q**2*(-1)**(sum(x)+i)*(2**127+i+3)
            den*=d&-d
        answer=F(0)
        for s,t,weight,lst in rows:
            # Each remote gets G precisely on the chosen outer subset.
            val=sum(c*prod(s**((1<<j)*x[j]) * (t**(2*j+x[j]) if u==j+1 else 1)
                           for u,x in zip(a,word,strict=True) if u!=-1 for j in range(2))
                    for c,a in lst)
            check(val==value(target,s,t))
            answer+=weight*val
        check(answer==target.get(key,0))
        result=answer*num/den
        check(result.denominator==1 and result%2==int(word==y))
        count+=1
    return dict(copies=3,columns=count,grid=len(rows),terms=len(nodes),target_key=list(key))


def placement(n,layout,cap):
    # Ungroup one ternary vertex index into several physical legs. Reinsert
    # markers that moved to A only at positions with no outgoing symbol.
    m=len(layout)
    expected=Counter(terms(n,m,cap))
    actual=Counter()
    for outer in product((0,1),repeat=n):
        J=[i for i,b in enumerate(outer) if b]
        for sent in product("0LR",repeat=len(J)):
            outgoing=sum(s!="0" for s in sent)
            if outgoing>cap:
                continue
            permitted=[]
            for s in sent:
                loc="A" if s=="0" else s
                permitted.append(([0] if loc=="A" else [])+[i+1 for i,v in enumerate(layout) if v==loc])
            for recv in product(*permitted):
                if sum(v>0 for v,s in zip(recv,sent,strict=True) if s=="0")>cap-outgoing:
                    continue
                word=[-1]*n
                for j,v in zip(J,recv,strict=True):
                    word[j]=v
                actual[tuple(word)]+=1
    check(actual==expected and sum(actual.values())==sum(
        comb(n,i)*m**i*2**(n-i) for i in range(cap+1)))
    return len(actual)


def failures():
    # With two equal G codes the single-error difference fails.
    miss=(0,0),(0,1)
    projected=lambda x:{(x[0],0):1}
    check(not add(projected(miss[0]),neg(projected(miss[1]))))
    check(any(v%2 for v in evaluate(miss[0],coefficients((miss[1],))).values()))
    # Equal additive codes on all three words make the last column a
    # multiple of the middle one. Use the same local exponent range.
    xs=((0,0,1),(0,1,0),(1,0,0))
    malformed=[]
    for x in xs:
        g=features(x)[1]
        repeated=Counter((0,u) for u in x)
        malformed.append((ONE,g,times(g,repeated)))
    alt={}
    for order in permutations(range(3)):
        term={(0,0):(-1)**sum(i>j for i,j in combinations(order,2))}
        for line,index in zip(malformed,order,strict=True):
            term=times(term,line[index])
        alt=add(alt,term)
    check(not alt)
    check(any(k%2 for k in evaluate(xs[0],coefficients(xs[1:])).values()))
    # Changing the constant cofactor by 2 preserves the mod-2 determinant
    # but gives 2/Q on a unit residual. This breaks integrality.
    v,w=(0,1),(1,0)
    a,b,c=coefficients((v,w))
    fake=add(a,{(0,0):2}),b,c
    check(evaluate(v,fake)=={(0,0):2} and 2%Q)
    return ["noninjective product", "reused local exponents", "mod-two zero before division"]


def run(out):
    one=[check_single(n) for n in (2,3,4)]
    table(out/"filter_tests.csv",one)
    rows=[]
    for n in range(1,5):
        for cap in range(n+1):
            for middle in product("ALR",repeat=2):
                layout="L"+"".join(middle)+"R"
                rows.append(dict(power=n,cap=cap,layout=layout,terms=placement(n,layout,cap)))
    table(out/"placement_tests.csv",rows)
    return dict(scaled_cells=sum(r["scaled_cells"] for r in one),power=power(),
                layouts=len(rows),placement_terms=sum(r["terms"] for r in rows),rejected=failures())
