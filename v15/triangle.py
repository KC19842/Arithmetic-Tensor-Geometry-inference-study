"""Integer and rational cross-checks for TRIANGLE.md. No floating-point rank tests."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import log2, prod
from random import Random
from support import HERE, compare_or_write, save, record, require

Q = 1 << 26
EYE = [[int(i == j) for j in range(8)] for i in range(8)]
CONS = [(2*(a//4)+(a//2)%2)*4+2*(a//4)+a%2 for a in range(8)]
Y = [[int(ij == CONS[a]) for ij in range(16)] for a in range(8)]
PLANES = list(product("vw", ((1,0),(0,1),(1,1))))


def tr(x):
    return [list(c) for c in zip(*x)]


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mm(x,y):
    cols=tr(y)
    return [[dot(a,b) for b in cols] for a in x]


def add(x,y,t=1):
    return [[a+t*b for a,b in zip(r,s)] for r,s in zip(x,y)]


def block(x,r,c):
    return [[x[i][j] for j in c] for i in r]


def energy(x):
    return sum(dot(r,r) for r in x)


def det(a):
    if not a:
        return 1
    if len(a)==1:
        return a[0][0]
    return sum((-1)**j*t*det([r[:j]+r[j+1:] for r in a[1:]]) for j,t in enumerate(a[0]) if t)


def adj(a):
    return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for r in a[:j]+a[j+1:]])
             for j in range(len(a))] for i in range(len(a))]


def pivots(a):
    """Column pivot indices via fraction-free row operations."""
    a=[list(r) for r in a]
    chosen=[]
    for j in range(len(a[0])):
        p=next((i for i,r in enumerate(a) if r[j]),None)
        if p is None:
            continue
        row=a.pop(p)
        chosen.append(j)
        for i,r in enumerate(a):
            if r[j]:
                a[i]=[u*row[j]-v*r[j] for u,v in zip(r,row)]
        if not a:
            break
    return chosen


def rank(a):
    return len(pivots(a))


def row_rank(a):
    """Separate elimination with rational normalization and incremental row insertion."""
    basis={}
    for row in a:
        x=list(map(Fraction,row))
        for j in range(len(x)):
            v=x[j]
            if not v:
                continue
            if j in basis:
                x=[p-v*q for p,q in zip(x,basis[j])]
            else:
                basis[j]=[t/v for t in x]
                break
    return len(basis)


def flat(x,axis):
    if axis==0:
        return x
    return [[x[a][4*i+j if axis==1 else 4*j+i] for a in range(8) for j in range(4)] for i in range(4)]


def first_order(e,y):
    # Rank of [[E,Y],[0,E]] minus rank E equals r+s.
    return rank([u+v for u,v in zip(e,y)]+[[0]*len(r)+r for r in e])-rank(e)


def entropy(out):
    grid=[(2*i+j,i,j) for i,j in product(range(2),repeat=2)]
    cases=[
        ("four_one",[(i,0,i) for i in range(4)]+[(4,1,0)],[1,2,2,2,3]),
        ("corner",[(0,0,0),(1,0,1),(2,0,2),(3,1,0),(4,2,0)],[1]*5),
        ("grid_isolate",grid+[(4,2,2)],[1]*5),
        ("grid_hook",grid+[(4,2,0),(4,0,2)],[2,2,2,2,1,1])]
    rows=[]
    for name,edges,weights in cases:
        L=sum(weights)
        b,c=([0,3,7],[0,1,7]) if name=="grid_hook" else ([0,5,10],[0,1,2,3])
        a={}
        for i,j,k in edges:
            require(a.setdefault(i,-b[j]-c[k])+b[j]+c[k]==0)
        lists=[list(a.values()),b,c]
        require(all(len(set(r))==len(r) for r in lists))
        marg=[]
        for site in range(3):
            counts=Counter()
            for edge,w in zip(edges,weights):
                counts[edge[site]]+=w
            marg.append([counts[t] for t in sorted(counts)])
        lhs=L**(3*L)
        rhs=2**(5*L)*prod(m**m for side in marg for m in side)
        require(lhs>rhs)
        rows.append(dict(support=name,integer_masses=" ".join(map(str,weights)),
                         marginals=" | ".join(" ".join(map(str,u)) for u in marg),
                         lhs=lhs,rhs=rhs,bits=f"{5+log2(lhs/rhs)/L:.9f}"))
    save(out/"entropy.csv",rows)
    return rows


def local(plane,u,site):
    """Embedding of the retained opposite covectors in a single sector."""
    which,x=plane
    chosen=[list(x)] if site==which else [[1,0],[0,1]]
    return [[0]*(2*u)+r+[0]*(2-2*u) for r in chosen]


def compress(pair):
    b=[(u,row) for u in (0,1) for row in local(pair[u],u,"v")]
    c=[(u,row) for u in (0,1) for row in local(pair[u],u,"w")]
    bc=list(product(b,c))
    perm=sorted(range(len(bc)),key=lambda i:bc[i][0][0]!=bc[i][1][0])
    full=tr([[x*y for x in bc[j][0][1] for y in bc[j][1][1]] for j in perm])
    p=mm(Y,full)
    require(all(all(x==0 for x in row[4:]) for row in p))
    # Permutation is bookkeeping for the calculation, never a joint physical operation.
    return full,[row[:4] for row in p]


OPTIONS=[(f"{a}{x[0]}{x[1]}_{b}{y[0]}{y[1]}",*compress(((a,x),(b,y))))
         for (a,x),(b,y) in product(PLANES,repeat=2)]


def extract(f,t):
    """Check all cells for one integral congruence certificate for this actual lift."""
    require(rank(f)==4 and energy(mm(f,f))==0 and energy(f)<=8)
    for option,full,s in OPTIONS:
        d=mm(f,s)
        k=rank(d)
        if k<2 or first_order(d,s)!=4:
            continue
        rows=pivots(tr(d))
        cols=pivots(d)
        n=block(d,rows,cols)
        delta=det(n)
        require(k==len(rows) and 0<abs(delta)<=16)
        i8=[EYE[i] for i in rows]
        z=[]
        for j in range(8):
            if j in rows:
                continue
            co=mm(block(d,[j],cols),adj(n))
            row=[delta*a-b for a,b in zip(EYE[j],mm(co,i8)[0])]
            require(max(map(abs,row))<=16 and not any(mm([row],d)[0]))
            z.append(row)
        ref=mm(i8,d)+mm(z,s)
        chosen=pivots(tr(ref))
        require(len(chosen)==4)
        g=[ref[i] for i in chosen]
        dv=det(g)
        require(0<abs(dv)<=64**4<Q)
        # Independently act on the original integral tensor, including wrong-sector entries.
        actual=mm(t,full)
        cleared=mm(z,actual)
        require(all(x%Q==0 for r in cleared for x in r))
        actual=mm(i8,actual)+[[x//Q for x in r] for r in cleared]
        final=mm(adj(g),[actual[i] for i in chosen])
        denom=abs(dv)&-abs(dv)
        for i,r in enumerate(final):
            for j,x in enumerate(r):
                require(x%denom==0 and x//denom%2==int(i==j),option,i,j)
        return option,k,dv,len(final[0])
    raise ValueError("no valid plane pair")


def kernel_profile(f):
    return tuple(4-rank(block(f,range(8),range(i,i+4))) for i in (0,4))


def minimum_energy(out):
    # A rank-four integral matrix of energy four has exactly four signed units in
    # different rows and columns. F^2=0 forces their source and target sets apart.
    # With disjoint columns, FS has disjoint nonzero columns for every S here.
    supports=[[[i for i,x in enumerate(col) if x] for col in tr(s)] for _,_,s in OPTIONS]
    observed=Counter()
    for sources in combinations(range(8),4):
        targets=sorted(set(range(8))-set(sources))
        p=sum(t<4 for t in targets)
        for perm in permutations(targets):
            for signs in product((-1,1),repeat=4):
                f=dict(zip(sources,zip(perm,signs)))
                for idx,plane in enumerate(supports):
                    # Directly test (4) on a basis for ker D and im D.
                    cols=[]
                    for group in plane:
                        v=[0]*8
                        for i in group:
                            if i in f:
                                j,sign=f[i]
                                v[j]=sign
                        if not any(v):
                            for i in group:
                                v[i]=1
                        cols.append(v)
                    if rank(cols)==4:
                        observed[p,idx]+=1
                        break
                else:
                    raise ValueError(f)
    require(sum(observed.values())==26880)
    save(out/"placements.csv",[dict(p0=p,p1=4-p,first_plane=OPTIONS[i][0],count=n)
                              for (p,i),n in sorted(observed.items())])
    return sum(observed.values())


def sparse_factors(rng):
    # F=U F0 U^-1 with integral shears. Carry a compatible modular completion too.
    used=set()
    for p in range(5):
        head=list(range(p))+list(range(4,8-p))
        tail=sorted(set(range(8))-set(head))
        for trial in range(64):
            rng.shuffle(tail)
            f=[[0]*8 for _ in range(8)]
            for i,j in zip(head,tail):
                f[i][j]=rng.choice([-1,1])
            j0=tr(f)
            for _ in range(trial%5):
                i,j=rng.sample(range(8),2)
                v=rng.choice((-1,1))
                def conjugate(x):
                    a=[row[:] for row in x]
                    a[i]=[t+v*s for t,s in zip(a[i],a[j])]
                    for row in a:
                        row[j]-=v*row[i]
                    return a
                g=conjugate(f)
                if energy(g)<=8:
                    f,j0=g,conjugate(j0)
            key=tuple(map(tuple,f))
            if key not in used:
                used.add(key)
                yield f,j0


def stress(out):
    rng=Random(152608)
    results=[]
    for index,(f,j0) in enumerate(sparse_factors(rng)):
        p0,p1=kernel_profile(f)
        for variant in ("rank_four","dense_lift"):
            j=mm(j0,Y) if variant=="rank_four" else [
                [rng.getrandbits(256)*rng.choice((-1,1)) for _ in range(16)] for _ in range(8)]
            t=add(add(mm(f,Y),Y,Q),j,Q*Q)
            require(rank(t)==(4 if variant=="rank_four" else 8))
            option,k,dv,count=extract(f,t)
            results.append(dict(example=index,kind=variant,energy=energy(f),p0=p0,p1=p1,plane=option,
                                k=k,determinant=dv,cells=4*count,
                                F=" ".join(f"{i},{j},{v}" for i,r in enumerate(f) for j,v in enumerate(r) if v)))
    require({r["energy"] for r in results}==set(range(4,9)))
    require({r["k"] for r in results}=={2,3,4})
    require(any(abs(r["determinant"])%2==0 for r in results))
    save(out/"stress.csv",results)
    return results


def explicit(out):
    pairs={"exact":[],"v_AB":[(i,i+2) for i in (0,1,4,5)],
           "w_AC":[(i,i+1) for i in (0,2,4,6)],"u_A_BC":[(i,i+4) for i in range(4)],
           "three_pairs":[(0,1),(2,3),(4,6)],"two_pairs":[(0,4),(1,6)],
           "mixed_orientations":[(0,1),(2,3),(4,6),(5,7)]}
    items=[]
    for name,edges in pairs.items():
        f=[[0]*8 for _ in range(8)]
        for i,j in edges:
            f[i][j]=1
        items.append((name,mm(f,Y),mm(tr(f),Y),8-len(edges)))
    for site in ("B","C"):
        e=[[0]*16 for _ in range(8)]
        j=[[0]*16 for _ in range(8)]
        for a,pos in enumerate(CONS):
            b,c=divmod(pos,4)
            (e if a<4 else j)[a][4*(b^2)+c if site=="B" else 4*b+(c^2)]=1
        items.append(("u_"+site,e,j,8))
    for m in (0,1):
        f=[[0]*8 for _ in range(8)]
        for i,j in pairs["v_AB"]:
            f[i][j]=1
        j=mm(tr(f),Y)
        # One incorrect-sector coordinate. One case preserves rank two at B.
        j[2][6]=1
        if m==0:
            j[2][2]=Q
        items.append((f"extra_{m}",mm(f,Y),j,5))
    summaries=[]
    cells=[]
    for name,e,j,expected in items:
        t=add(add(e,Y,Q),j,Q*Q)
        require(energy(e)<=8)
        for i,r in enumerate(t):
            for bc,val in enumerate(r):
                got=round(Fraction(val,Q))%Q
                require(got==Y[i][bc])
                cells.append(dict(name=name,a=i,b=bc//4,c=bc%4,Y=Y[i][bc],E=e[i][bc],J=j[i][bc],T=val,decoded=got))
        rs=[rank(flat(t,i)) for i in range(3)]
        require(rs==[row_rank(flat(t,i)) for i in range(3)] and rs[0]==expected,name,rs)
        lb=[first_order(flat(e,i),flat(Y,i)) for i in range(3)]
        require(all(l<=r for l,r in zip(lb,rs)))
        if rs[0]==4 or rs[0]==5 and min(rs[1:])==2:
            f=block(e,range(8),CONS)
            require(e==mm(f,Y))
            option,k,dv,_=extract(f,t)
        else:
            option,k,dv="","",""
        summaries.append(dict(name=name,energy=energy(e),rank_a=rs[0],rank_b=rs[1],rank_c=rs[2],
                              lower_a=lb[0],lower_b=lb[1],lower_c=lb[2],plane=option,k=k,determinant=dv))
    require(any(r["rank_a"]==5 and r["rank_b"]==2 for r in summaries))
    save(out/"witnesses.csv",summaries)
    save(out/"cells.csv",cells)
    return summaries


def balance():
    # Verify the local addressing of balanced words in all four orientations.
    nchecked=0
    for active in product("BC",repeat=2):
        for n in (1,2,3):
            for u in product(range(2),repeat=2*n):
                if sum(u)!=n:
                    continue
                positions=[i for val in (0,1) for i,t in enumerate(u) if t==val]
                images=set()
                for bit in product(range(2),repeat=2*n):
                    a=tuple(bit[i] for i in positions)
                    b=tuple(bit[i] for i in positions if active[u[i]]=="B")
                    c=tuple(bit[i] for i in positions if active[u[i]]=="C")
                    require(len(b)+len(c)==2*n)
                    require(a==(b+c if active[0]=="B" else c+b))
                    images.add((b,c))
                    nchecked+=1
                require(len(images)==4**n)
    return nchecked


def run(out):
    table=entropy(out)
    ex=explicit(out)
    reps=stress(out)
    count=minimum_energy(out)
    summary=dict(q=Q,budget_integer=8,proof_minimum="5/2",exact="7/2",
                 certificate_scope="Computational cross-checks only. See TRIANGLE.md for the universal proof.",
                 witnesses=len(ex),decoder_cells=128*len(ex),signed_minimum_energy_F=count,
                 stress_factors=len(reps)//2,stress_certificates=len(reps),stress_cells=sum(r["cells"] for r in reps),
                 stress_determinant_max=max(abs(r["determinant"]) for r in reps),
                 balanced_edges=balance(),tight_certificates=len(table))
    record(out/"summary.json",summary)
    print(summary,flush=True)


if __name__=="__main__":
    compare_or_write(run,HERE/"results"/"triangle")
