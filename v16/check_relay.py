"""Independent interpolation, hybrid-word and covering checks for RELAY.md."""
from collections import Counter
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from itertools import combinations,permutations,product
from math import comb,prod
from random import Random
from evidence import require,write
from relay import SHAPES,GRID,regimes,dichotomy
from residuals import Q


def poly_product(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def interpolant(k,nodes,values):
    # A numerically more redundant common denominator than a Vandermonde.
    roots=[nodes[i] for i in k]
    den=[prod(a-b for b in roots if b!=a) for a in roots]
    d=prod(den)
    p=[0]*len(k)
    for i in range(len(k)):
        g=[values[k[i]]*d//den[i]]
        for j,b in enumerate(roots):
            if j!=i:
                g=poly_product(g,[-b,1])
        p=[a+c for a,c in zip(p,g)]
    require(all(eval_at(p,nodes[i])==d*values[i] for i in k))
    return d,p


def eval_at(poly,node):
    return sum(a*node**r for r,a in enumerate(poly))


def terms(p,nodes,actual):
    # The intermediate reader groups coefficient monomials by multiplicities.
    m=len(actual)
    data=[]
    for j in range(m+1):
        for tag in combinations(actual,j):
            rest=sorted(set(actual)-set(tag))
            co=Counter()
            for ids in product(range(m),repeat=len(rest)):
                co[tuple(sorted(ids))]+=prod(nodes[i]**v for i,v in zip(rest,ids))
            require(len(co)==(comb(2*m-j-1,m-j) if m else 1))
            d=sum(a*prod(p[i] for i in ids) for ids,a in co.items())
            require(d==prod(eval_at(p,nodes[i]) for i in rest))
            data.append((tag,(-1)**(m-j)*d))
    return data


def exact_cells(out):
    # The remote word x has two letters. B sees floor(x/2), the other reader x mod 2.
    data=[]
    rng=Random(160719)
    for shape in ("CCCC","CCFF","CCFT","CFTT","CTTT","TTTT"):
        checked=wrong_sets=survive=0
        m=shape.count("T")
        for seq in sorted(set(permutations(shape))):
            target=[2*int(c!="C")+rng.randrange(2) for c in seq]
            bad=[x^2 if c=="F" else x^1 if c=="T" else -1 for c,x in zip(seq,target)]
            forced=[i for i,c in enumerate(seq) if c=="F"]
            k=[i for i,c in enumerate(seq) if c=="T"]
            diag=[rng.choice((0,1,-2,2**24)) for _ in seq]
            div=prod((Q+x)&-(Q+x) for x in diag)
            lifts=[[rng.getrandbits(180)*rng.choice((-1,1)) for _ in range(4)] for _ in seq]
            for node_base,symbol_base in ((2,3),(-3,5),(5,-2)):
                nodes=[node_base**(i+1) for i in range(4)]
                h=[symbol_base**x for x in range(4)]
                d,p=interpolant(k,nodes,[h[x] if x>=0 else None for x in bad])
                cache={actual:terms(p,nodes,actual)
                       for actual in combinations([i for i in range(4) if i not in forced],m)}
                for word in product(range(4),repeat=4):
                    checked+=1
                    actual=tuple(i for i,x in enumerate(word) if i not in forced and x>=2)
                    if len(actual)!=m or not all(word[i]>=2 for i in forced):
                        continue
                    wrong_sets+=int(tuple(k)!=actual)
                    survive+=1
                    mask=0
                    for tag,scalar in cache[actual]:
                        # A sends a coefficient and the B reader tests/weights the tag.
                        b=prod(symbol_base**(2*(word[i]//2)) for i in tag)
                        c=prod(symbol_base**(word[i]%2) for i in tag)
                        mask+=scalar*d**len(tag)*b*c
                    require(mask==prod(d*h[word[i]]-eval_at(p,nodes[i]) for i in actual))
                    if any(x==z for x,z in zip(word,bad)):
                        require(mask==0)
                    val=prod((Q+diag[i])*int(x==target[i])+int(x==bad[i])+Q*Q*lifts[i][x]
                             for i,x in enumerate(word))
                    require(mask*val%div==0)
                    if list(word)!=target:
                        require(mask*val//div%2==0)
                    else:
                        require(mask!=0)
            # On target, over F2 the monomial with least node exponent comes
            # from the ordered distinct degrees of the squared Vandermonde.
            deg=[sum((i+1)*r for i,r in zip(k,s)) for s in permutations(range(m))]
            require(deg.count(min(deg))==1)
            require(all(target[i]!=bad[i] for i in k))
        data.append(dict(type=shape,words=checked,bit_pass=survive,wrong_set_pass=wrong_sets))
    require(sum(r["wrong_set_pass"] for r in data)>0)
    write(out/"relay_cells.csv",data)
    return sum(r["words"] for r in data)


def schedules():
    # Different algorithm: solve the one-dimensional concave maximization numerically
    # at high precision. The rigorous outward checks are in relay.py.
    worst=D('-Infinity')
    tested=0
    with localcontext() as ctx:
        ctx.prec=56
        one=D(1)
        def log(x):
            return x.ln()/D(2).ln()
        def term(x,y):
            return x*log(x/y) if x else D(0)
        def ent(x,y):
            return -term(x,x+y)-term(y,x+y)
        for n,(a,s,b) in SHAPES.items():
            a,s,b=[D(x)/1000 for x in (a,s,b)]
            for i,r in enumerate(regimes(n)):
                f,t=D(r["f_hundredths"])/100,D(r["t_hundredths"])/100
                require(F(r["lambda_from"])==F(i,GRID) and F(r["lambda_to"])==F(i+1,GRID))
                lo,hi=D(0),t
                if t:
                    for _ in range(96):
                        x=(lo+hi)/2
                        if s*log((1-x)/x)>a*log((2*t-x)/(t-x)):
                            lo=x
                        else:
                            hi=x
                x=(lo+hi)/2
                charge=a*(ent(f,1-f)+ent(t,t-x))+s*ent(x,1-x)
                for j in (i,i+1):
                    z=D(j)/GRID
                    loss=charge+term(1-f-t,one/3)+term(f,z/3)+term(t,(1-z)/3)
                    require(loss<=D(r["upper_femto"])/10**15+D("1e-48"),r,loss)
                    worst=max(worst,loss)
                    tested+=1
            d=dichotomy(n)
            frac=lambda k:D(F(d[k]).numerator)/F(d[k]).denominator
            T=frac("switch")
            eps=1/D(Q**2-1)
            base=1-2*T-eps
            v=(T-base)/(1-b)
            pc=base-v/3
            pd=1-2*base-eps-5*v/4
            require(abs(pc-frac("captured_clean"))<D("1e-50"))
            require(abs(pd-frac("captured_dirty"))<D("1e-50"))
            limits=[-log(T)]
            for r in regimes(n):
                dirty=D(r["f_hundredths"]+r["t_hundredths"])/100
                limits.append(D(r["upper_femto"])/10**15-(1-dirty)*log(3*pc)-dirty*log(3*pd))
            require(max(limits)<=frac("bound")<log(D(3)))
    return dict(endpoints=tested,observed_largest=format(worst,".15f"))


def prefix_classes(out):
    # Direct proof of the conditional type identity on every nonempty binary-pair subset.
    # For each prescribed type and prefix, every listed next word extends to a full row.
    rows=[]
    alphabet=list(product(range(2),repeat=2))
    for mask in range(1,16):
        active=[v for j,v in enumerate(alphabet) if mask>>j&1]
        valid=sorted(set(permutations(active)))
        n=len(active)
        freqs=Counter(x for x,y in active)
        starts={tuple(x for x,y in v) for v in valid}
        others={u:{tuple(y for x,y in v) for v in valid if tuple(x for x,y in v)==u} for u in starts}
        require(len(starts)==comb(n,freqs[0]))
        sizes={len(z) for z in others.values()}
        require(len(sizes)==1 and len(starts)*next(iter(sizes))==len(valid))
        universe=list(product((0,1),repeat=n))
        def cover(sets):
            left={(i,v) for i,_ in enumerate(sets) for v in universe}
            selected=[]
            while left:
                candidates=[]
                for t in universe:
                    pairs={(i,tuple(a^b for a,b in zip(w,t))) for i,z in enumerate(sets) for w in z}
                    candidates.append((len(pairs&left),t,pairs))
                _,t,hit=max(candidates,key=lambda v:v[0])
                require(hit&left)
                selected.append(t)
                left-=hit
            return selected
        p=cover([starts])
        q=cover(list(others.values()))
        for a,b in product(universe,repeat=2):
            pre=next(x for t in p if (x:=tuple(v^w for v,w in zip(t,a))) in starts)
            post=next(x for t in q if (x:=tuple(v^w for v,w in zip(t,b))) in others[pre])
            require(tuple(zip(pre,post)) in valid)
        rows.append(dict(mask=mask,n=n,prefix_list=len(p),second_list=len(q),assignments=4**n))
    write(out/"conditional_cover.csv",rows)
    return sum(r["assignments"] for r in rows)


def run(out):
    return dict(schedules=schedules(),cells=exact_cells(out),conditional=prefix_classes(out))
