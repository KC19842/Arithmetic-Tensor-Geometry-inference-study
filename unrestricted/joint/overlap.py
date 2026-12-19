"""Exact elimination for two binary labels on ABC and AB."""
from collections import Counter
from itertools import combinations, product

Q=1<<26


def ranktest(errors, transpose):
    # For the flattening row j and column 2*k+c the residual cells are indexed by (j,k,c).
    # Pick a pivot pair mod two and check every remaining entry by the Schur complement.
    rows=[{} for i in range(4)]
    for a,b,c,v in errors:
        if transpose:
            a,b=b,a
        rows[a][2*b+c]=v
    odd=[sum(1<<j for j,u in r.items() if u&1) for r in rows]
    x=next((i for i,u in enumerate(odd) if u),None)
    if x is None:
        return False
    y=next((i for i,u in enumerate(odd) if u and u!=odd[x]),None)
    if y is None or any(u not in (0,odd[x],odd[y],odd[x]^odd[y]) for u in odd):
        return False
    first=odd[x]
    second=odd[y]
    bit=first&-first
    i=bit.bit_length()-1
    if second&bit:
        second^=first
    j=(second&-second).bit_length()-1
    for k,r in enumerate(rows):
        t=2*k+k//2
        r[t]=r.get(t,0)+Q
    p,r=rows[x],rows[y]
    a,b,c,d=p.get(i,0),p.get(j,0),r.get(i,0),r.get(j,0)
    det=a*d-b*c
    assert det&1
    for k,w in enumerate(rows):
        if k in (x,y):
            continue
        u,v=w.get(i,0),w.get(j,0)
        m,n=u*d-v*c,v*a-u*b
        for t in range(8):
            if (det*w.get(t,0)-m*p.get(t,0)-n*r.get(t,0))%(Q*Q):
                return False
    return True


def pencil(errors):
    # Coefficients of x^2, xy and y^2 in all 2-minors of the two slices mod two.
    T=[[[0,0] for _ in range(4)] for i in range(4)]
    for i,j,c,v in errors:
        T[i][j][c]=v&1
    profile=set()
    for a,b in combinations(range(4),2):
        for i,j in combinations(range(4),2):
            (s,t),(u,v)=T[a][i],T[a][j]
            (k,l),(m,n)=T[b][i],T[b][j]
            z=((s*m-u*k)%2,(s*n+t*m-u*l-v*k)%2,(t*n-v*l)%2)
            if any(z):
                profile.add(z)
    return tuple(sorted(profile))


def patterns():
    cells=list(product(range(4),range(4),range(2)))
    for k in range(5):
        for loc in combinations(cells,k):
            for values in product((-1,1),repeat=k):
                yield k,tuple(t+(v,) for t,v in zip(loc,values))
    for t in cells:
        for v in (-2,2):
            yield 4,(t+(v,),)


def reference(e):
    """Second elimination. Test ordinary 3-minors divisible by Q^2.

    For each flattening, restrict first to columns where the two copies
    agree. A rank <= 2 lift needs >= 2 odd residual pivots on this block.
    The full 4 x 8 matrix must then have every 3-minor divisible by Q^2.
    """
    for rev in (0,1):
        entries={(x[rev],x[1-rev],x[2]):x[3] for x in e}
        pairs=[(i,j) for i,j,c in entries if c==j//2 and entries[i,j,c]&1]
        if len(pairs)<2:
            return False
        bits={(i,j) for i,j in pairs}
        if not any(i!=k and j!=l and ((i,l) not in bits or (k,j) not in bits)
                   for (i,j),(k,l) in combinations(pairs,2)):
            return False
        cols=[[entries.get((i,j,c),0)+Q*(i==j and i//2==c)
               for i in range(4)] for j in range(4) for c in range(2)]
        cols=[v for v in cols if any(v)]
        for p,r,s in combinations(cols,3):
            for i,j,k in combinations(range(4),3):
                det=(p[i]*(r[j]*s[k]-s[j]*r[k])
                     -p[j]*(r[i]*s[k]-s[i]*r[k])
                     +p[k]*(r[i]*s[j]-s[i]*r[j]))
                if det%(Q**2):
                    return False
    return True


def run():
    stats=[Counter(total=0,first=0,both=0,cross=0) for k in range(5)]
    profiles=Counter()
    kept=[]
    for k,e in patterns():
        r=stats[k]
        r['total']+=1
        independent=reference(e)
        if not ranktest(e,False):
            assert not independent
            continue
        r['first']+=1
        passes=ranktest(e,True)
        assert passes==independent
        if not passes:
            continue
        r['both']+=1
        pr=pencil(e)
        profiles[pr]+=1
        r['cross']+=int(any(j for i,j,k in pr))
        kept.append((e,pr))
    assert sum(r["total"] for r in stats)==617153
    assert profiles==Counter({((0,1,0),):16})
    return stats,profiles,kept


if __name__=="__main__":
    s,p,k=run()
    print(s,p,k[:3])
