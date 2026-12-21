"""Check the geometric profiles independently and enumerate small marker tensors."""
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter,defaultdict
from certify import check,read,Q,table
from finite_tests import multiply,interpolation


def decimal(s):
    t=F(s)
    return D(t.numerator)/t.denominator


def ln2(x):
    return x.ln()/D(2).ln()


def profile(row):
    # No imports of the primary log, geometry, minimax or entropy functions.
    m=int(row["readers"])
    y={2:D(".25"),4:D(".375"),8:D(".4375")}[m]
    delta=(1+y*y).sqrt()+y
    x,z,h,b=map(decimal,(row["weight1"],row["weight2"],row["hub"],row["bound_b"]))
    a=h/delta
    r=((1-h)**2+y*y).sqrt()/delta
    check(0<=D(row["distance_a_up"])-a<D("1.1e-15") and 0<=D(row["distance_r_up"])-r<D("1.1e-15"))
    weights=(1-x-z,x,z)
    remote=(1-(x+z)/2,x/2,z/2)
    check(min(weights+remote)>0)
    true=[weights[j]**(a/b)*(remote[0]*remote[j])**(r/b) for j in range(3)]
    original=2**(-D(1)/b)
    e0,e1,e2,t=[F(row[field]) for field in ("zero","one","two","ordinary")]
    check(all(-D("1e-65")<=u-decimal(v)<D("1.02e-16") for u,v in zip(
        [*true,original],(e0,e1,e2,t),strict=True)))
    for i in range(3):
        for j in range(i+1):
            check(true[j]>=true[i],"replacing an error class by a lower marker")
    # Dual proof of the uniform bound, using the three possible class costs and
    # the worst discarded cost 3. It does not use a case split in the clean mass.
    mix=t/(t+e0-2*e1+e2)
    check(0<mix<1)
    values=[mix*u+(1-mix)*v for u,v in zip((e0,e1,e2,0),(t,t,0,0),strict=True)]
    step=values[1]-values[0]
    check(step<0 and values[2]==values[0]+2*step and values[3]>=values[0]+3*step)
    eps=F(1,Q*Q-1)
    mass=values[0]+(1+eps)*step
    check(mass==F(row["mass_lower"]) and mass>0)
    charge=-b*ln2(decimal(mass))
    check(0<=D(row["loss_up"])-charge<D("1.1e-15"))
    # Independently evaluate the active vertex of the primal.
    p=F(row["switch"])
    d=1-2*p-eps
    v=1-p-d
    check(min(p,d,v)>0 and d+2*v==1+eps)
    check((p+d)*t==mass==p*e0+d*e1+v*e2)
    check(F(row["slope"])==e0-2*e1+e2 and F(row["intercept"])==mass-p*F(row["slope"]))


def add(*polys):
    c=Counter()
    for p in polys:
        c.update(p)
    return {i:k for i,k in c.items() if k}


def neg(p):
    return {j:-v for j,v in p.items()}


def basis(x):
    # Three distinct exponent ranges. Keep the second function additive at all sites.
    return [{0:1}]+[dict.fromkeys([j*(2*i+u) for i,u in enumerate(x)],1) for j in (1,2)]


def cofactor(bad):
    if not bad:
        return [{0:1},{},{}]
    if len(bad)==1:
        return [neg(basis(bad[0])[1]),{0:1},{}]
    _,a,b=basis(bad[0])
    _,c,d=basis(bad[1])
    return [add(multiply(a,d),neg(multiply(b,c))),add(b,neg(d)),add(c,neg(a))]


def row(word,c):
    return add(*(multiply(x,y) for x,y in zip(basis(word),c,strict=True)))


def value(p,t):
    return sum(k*t**i for i,k in p.items())


def marked_value(word,c,t):
    # Dispatch each nonzero marker to exactly one actual site.
    ans=value(c[0],t)
    for j in (1,2):
        for site in range(len(word)):
            ans+=value(c[j],t)*t**(j*(2*site+word[site]))
    return ans


def filter_checks():
    words=list(product(range(2),repeat=3))
    n=cases=wrong=terms=0
    for y in words:
        for count in range(3):
            for vs in combinations([x for x in words if x!=y],count):
                cases+=1
                poly=cofactor(vs)
                check(all(not row(v,poly) for v in vs))
                target=row(y,poly)
                j=min(k for k,v in target.items() if v&1)
                # Over F2 the three-row determinant is the product of the three differences.
                if len(vs)==2:
                    p={0:1}
                    for a,b in combinations((y,*vs),2):
                        p=multiply(p,add(basis(a)[1],neg(basis(b)[1])))
                    check(all(a%2==0 for a in add(p,neg(target)).values()))
                    check(j<=15)
                for x in words:
                    f=row(x,poly)
                    for t in (-3,1,2,7):
                        check(value(f,t)==marked_value(x,poly,t))
                        terms+=1
                    for err,J in product((1-Q,-1,0,Q//2,Q-1),(-2**293+3,0,5,2**401-13)):
                        divisor=(Q+err)&-(Q+err)
                        num=(Q+err)*int(x==y)+Q**2*J
                        if x in vs:
                            num+=(-3,7)[vs.index(x)]
                        check(all(v*num%divisor==0 for v in f.values()))
                        result=f.get(j,0)*num//divisor
                        check(result%2==int(x==y))
                        n+=1
                        wrong+=int(x!=y)
    # The real-valued cross terms are essential. Using only a mod-2 zero fails.
    y,v,w=words[0],words[1],words[2]
    f,g=(basis(a)[1] for a in (v,w))
    fake=[multiply(f,g),neg(add(f,g)),{0:1}]
    check(all(n%2==0 for n in row(v,fake).values()))
    check(any(n%Q for n in row(v,fake).values()))
    return dict(fibres=cases,local_evaluations=terms,cells=n,wrong=wrong,
                bad_square_shortcut_rejected=True)


def power():
    # On four actual sites, contract the marker tensor on a common grid in two copies.
    words=list(product((0,1),repeat=4))
    y=(words[6],words[9])
    bad=((words[2],words[4]),(words[14],))
    coeff=[cofactor(b) for b in bad]
    p=multiply(row(y[0],coeff[0]),row(y[1],coeff[1]))
    k=min(i for i,v in p.items() if v&1)
    grid=range(1,30)    # degree at most 3*7 + 7
    lag=[z.get(k,0) for z in interpolation(grid)]
    mapped=[{x:[marked_value(x,c,t) for t in grid] for x in words} for c in coeff]
    checks=0
    for w in product(words,repeat=2):
        cut=Q**2
        val=1
        for i,x in enumerate(w):
            J=(-1)**(sum(x)+i)*(2**(80+i)+words.index(x)+13)
            val*=Q*int(x==y[i])+int(x in bad[i])+Q*Q*J
        projected=sum(a*b*c for a,b,c in zip(lag,mapped[0][w[0]],mapped[1][w[1]],strict=True))
        check(projected==multiply(row(w[0],coeff[0]),row(w[1],coeff[1])).get(k,0))
        result=projected*val/cut
        check(result.denominator==1 and result%2==int(w==y))
        checks+=1
    return checks


def nodes(depth,readers,cap):
    # Symbol zero activates no receiver. Otherwise exactly one receiver gets the symbol.
    basis=[(0,)+(0,)*readers]
    for marker in (1,2):
        for j in range(readers):
            basis.append((marker,)+tuple(marker*int(i==j) for i in range(readers)))
    for terms in product(basis,repeat=depth):
        a,*z=zip(*terms,strict=True)
        if a.count(2)<=cap[2] and a.count(0)>=cap[0]:
            yield (a,*z)


def regroup(depth,m,cap,layout):
    # Compare the full tensor with expansion at each location of the three-wire construction.
    original=set(nodes(depth,m,cap))
    check(set(layout)>={"L","R"})
    expected=set()
    moves=0
    # Node A may have absorbed an additional reader. Constraint is on the original first leg.
    entries=defaultdict(dict)
    for key in original:
        left,right=tuple(tuple(sum(k) for k in zip(*(q for p,q in zip(layout,key[1:],strict=True)
            if p==s),strict=True)) for s in ("L","R"))
        a=tuple(u+v for u,v in zip(left,right,strict=True))
        hub=(a,left,right)
        check(all(not i*j for i,j in zip(left,right,strict=True)))
        parts=[(key[0],)+tuple(q for p,q in zip(layout,key[1:],strict=True) if p=="A")]
        parts+=[tuple(q for p,q in zip(layout,key[1:],strict=True) if p==s) for s in ("L","R")]
        for side,(word,block) in enumerate(zip(hub,parts,strict=True)):
            entries[side,word].setdefault(block,1)
    for hub in nodes(depth,2,cap):
        for a,b,c in product(*(entries[j,w] for j,w in enumerate(hub))):
            block=dict(A=iter(a[1:]),L=iter(b),R=iter(c))
            key=(a[0],)+tuple(next(block[p]) for p in layout)
            check(key not in expected)
            expected.add(key)
            moves+=1
    check(expected==original)
    return moves


def profiles(out):
    rows=read(out/"marker_profiles.csv")
    with localcontext() as ctx:
        ctx.prec=76
        for r in rows:
            profile(r)
    tested=[]
    for m in (2,3,4,5):
        for depth in (1,2,3):
            for cap in ((0,depth,0),(0,0,depth),(depth//2,depth-1-depth//2,1)):
                for layout in [("L",*s,"R") for s in product("LR",repeat=m-2)]+(
                    [("L",*s,"R","A") for s in product("LR",repeat=m-3)] if m>=3 else []):
                    n=regroup(depth,m,cap,layout)
                    tested.append(dict(depth=depth,readers=m,layout="".join(layout),
                                   clean=cap[0],one=cap[1],two=cap[2],terms=n))
    table(out/"marker_regroup.csv",tested)
    return dict(profiles=len(rows),**filter_checks(),two_copy_cells=power(),
                regroupings=len(tested),regrouped_terms=sum(r["terms"] for r in tested))
