"""Finite checks of the saturation argument. No matrix library or floating rank tests."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random
from evidence import require,write
from residuals import Q,EPS

DELTA=F(1,2**30)


def mod2_rank(vectors):
    basis={}
    for v in vectors:
        while v:
            i=v.bit_length()
            if i not in basis:
                basis[i]=v
                break
            v^=basis[i]
    return len(basis)


def saturate(rows,m,cutoff):
    """Scale one power at a time. Later pivot columns may not be in increasing order."""
    rows=[r[:] for r in rows]
    good=[]
    for k in range(cutoff):
        while rows:
            pos=next(((i,j) for i,r in enumerate(rows) for j,x in enumerate(r[:m]) if x&1),None)
            if pos is None:
                require(all(v%2==0 for r in rows for v in r))
                rows=[[v//2 for v in r] for r in rows]
                break
            i,j=pos
            pivot=rows.pop(i)
            require(all(x%2==0 for x in pivot[m:]))
            good.append((k,pivot))
            # Odd factors can be inverted modulo 2^cutoff. Reduce to control bit growth.
            mod=1<<(cutoff-k)
            rows=[[(a*pivot[j]-b*r[j])%mod for a,b in zip(r,pivot)] for r in rows]
    require(mod2_rank([sum((x%2)<<i for i,x in enumerate(r)) for _,r in good])==len(good))
    return good


def full_examples(out):
    # Two remote words at a triangle, each reading one common and one private bit.
    correct=[(2*u+v,2*u+w) for u,v,w in product(range(2),repeat=3)]
    false=sorted(set(product(range(4),repeat=2))-set(correct))
    require(len(false)==8)
    r=Random(163551)
    data=[]
    for trial in range(192):
        e=[[0]*16 for _ in range(8)]
        noise=[[r.choice((-1,1))*r.getrandbits(512) for _ in range(16)] for _ in range(8)]
        mode=trial%4
        if mode==0:
            # Principal block has rank four over the rationals before adding the dense lift.
            # Opposite-sector lifts may have arbitrary entries.
            for a in range(0,8,2):
                e[a][a+1]=r.choice((-1,1))
                noise[a+1][a]=e[a][a+1]
                for i in range(8):
                    for j in range(8):
                        if i//2!=j//2 or i%2==0 or j%2==1:
                            noise[i][j]=0
        elif mode==1:
            for a in range(8):
                e[a][(a+1)%8]=r.choice((-1,1))
        else:
            for a in r.sample(range(8),r.randrange(5,9)):
                e[a][r.randrange(8 if mode==2 else 16)]=r.choice((-1,1))
        require(sum(x*x for row in e for x in row)<=8)
        t=[[Q*int(a==j)+e[a][j]+Q*Q*noise[a][j] for j in range(16)] for a in range(8)]
        require(all(round(F(t[a][j],Q))%Q==int(a==j) for a in range(8) for j in range(16)))
        selected=[a for a in range(8) if not any(e[a][8:])]
        piv=saturate([t[a] for a in selected],8,52)
        require(2*len(piv)>=len(selected) and (mode!=0 or len(piv)==4))
        data.append(dict(example=trial,kind=("paired","cycle","consistent","mixed")[mode],
                      usable=len(selected),rank=len(piv),orders=" ".join(str(i) for i,_ in piv)))
    write(out/"saturation.csv",data)
    return len(data)


def exhaustive(out):
    # At small moduli the finite check counts nonzero elementary divisors
    # by direct enumeration of the image modulo q^2, intersected with its order-two part.
    hist=Counter()
    for b in (1,2):
        q=1<<b
        mod=q*q
        for v in product(range(-2,3),repeat=4):
            x,y,z,w=v
            a=[[q+x,y,mod*3],[z,q+w,-mod*5]]
            piv=saturate(a,2,2*b)
            space={(i*(q+x)+j*z,i*y+j*(q+w)) for i,j in product(range(mod),repeat=2)}
            image={(a%mod,c%mod) for a,c in space if (2*a)%mod==(2*c)%mod==0}
            require(len(image)==2**len(piv))
            hist[b,len(piv)]+=1
    write(out/"small_saturation.csv",[dict(bits=b,rank=r,matrices=n) for (b,r),n in sorted(hist.items())])
    return sum(hist.values())


def rank_budget():
    require(EPS+F(3,52*(Q-1))<DELTA)
    require(F(1,Q-1)**2>EPS)
    require(F(1,2)*(1-DELTA)>0 and F(1,2)*2*DELTA<1)
    return dict(delta=str(DELTA),squared_allowance=str(EPS))


def run(out):
    return dict(constants=rank_budget(),saturation=full_examples(out),enumerated=exhaustive(out))
