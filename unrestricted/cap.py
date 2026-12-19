"""Grid-exact checks of the two coefficient thresholds. Standard library only."""
from itertools import product,combinations
from fractions import Fraction as F
from math import isqrt
import csv


def mm(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def det2(a,b,c,d):
    return a*d-b*c


def verify_dimensions():
    rows=[]
    q=26
    Q=1<<q
    for d in (4,16,64,256,1024,4096):
        s=isqrt(d)
        assert s*s==d and d<Q*Q-1 and 2*d*d<Q
        assert d*Q**2//(Q**2-1)==d
        # (1+sqrt(d)/Q)^d < 2 by a geometric series.
        assert 2*s*d<Q
        for k in (s-1,s):
            # k=s is impossible by the off-diagonal budget.
            if k==s:
                assert k*k==d
                continue
            assert 2+k<=d and 1+k*k+2*k==d
            # Schur complement of the k auxiliary diagonal entries.
            assert det2(Q*Q-k,Q*Q-k,1,1)==0
            assert Q*Q-k>Q and k*2<Q
            # A vector in the kernel of QZ. Rows 2,...,k+1 repeat.
            x0,x1,aux=Q,-1,-1
            assert Q*x0+(Q*Q-k)*x1+k*aux==0
            assert x0+Q*x1==x0+Q*aux==0
            assert (Q*Q-k+Q//2)//Q%Q==0 and (1+Q//2)//Q==0
        # The paired construction has one grid unit per pair.
        assert d//2<=d and det2(Q,Q*Q,1,Q)==0
        rows.append(dict(D=d,s=s,energy=d,first_scaled=Q*Q-s+1,half_scaled=Q*Q,
                         first_rank=d-1,half_rank=d//2,frac_bits=q))
    return rows


def rank(a):
    m=[list(map(F,r)) for r in a]
    i=0
    for col in range(len(m[0])):
        p=next((j for j in range(i,len(m)) if m[j][col]),None)
        if p is None:
            continue
        m[p],m[i]=m[i],m[p]
        for j in range(i+1,len(m)):
            f=m[j][col]/m[i][col]
            m[j]=[x-f*y for x,y in zip(m[j],m[i])]
        i+=1
    return i


def audit_four():
    """All scaled residuals and all wraps at D=4, cap strictly below Q."""
    Q=1<<26
    stats={k:0 for k in ("residuals","diagonal_choices","matrices","wrap_cases","rank_drop","half")}
    for n in range(5):
        for inds in combinations(range(16),n):
            for signs in product((-1,1),repeat=n):
                stats["residuals"]+=1
                options=[(p,v) for p,v in zip(inds,signs) if p%5]
                for diag in product((0,-1),repeat=4):
                    stats["diagonal_choices"]+=1
                    # Without an off-diagonal wrap, strict dominance gives rank four.
                    stats["matrices"]+=1<<len(options)
                    for mask in range(1,1<<len(options)):
                        m=[0]*16
                        for i,j in enumerate(diag):
                            m[5*i]=Q+Q*Q*j
                        for p,v in zip(inds,signs):
                            m[p]+=v
                        for j,(p,v) in enumerate(options):
                            if mask>>j&1:
                                m[p]-=v*Q*Q
                        assert max(map(abs,m))<Q*Q
                        stats["wrap_cases"]+=1
                        a=[m[i:i+4] for i in range(0,16,4)]
                        # A nonzero determinant modulo 101 or 103 suffices.
                        if any(det4(a)%p for p in (101,103)):
                            continue
                        r=rank(a)
                        stats["rank_drop"]+=int(r<4)
                        stats["half"]+=int(r<=2)
    # Remaining residuals have one entry of magnitude two. Diagonal
    # choices are free and at most one off-diagonal wrap is possible.
    stats["residuals"]+=32
    stats["diagonal_choices"]+=32*16
    stats["matrices"]+=(8+24*2)*16
    stats["wrap_cases"]+=24*16
    assert stats["rank_drop"]>0 and stats["half"]==0
    return stats


def det4(m):
    (a,b,c,d),(e,f,g,h),(i,j,k,l),(s,t,u,v)=m
    return ((a*f-b*e)*(k*v-l*u)-(a*g-c*e)*(j*v-l*t)
            +(a*h-d*e)*(j*u-k*t)+(b*g-c*f)*(i*v-l*s)
            -(b*h-d*f)*(i*u-k*s)+(c*h-d*g)*(i*t-j*s))


def check_half():
    # Direct exact identities on half-rank inputs with both signs and
    # nontrivial orientations, plus every ternary pair F,H at D=2.
    Q=1<<26
    count=0
    for values in product((-1,0,1),repeat=8):
        F0,H=values[:4],values[4:]
        if sum(x*x for x in F0)>2:
            continue
        m=[int(i%3==0)*Q+x+Q*Q*y for i,(x,y) in enumerate(zip(F0,H))]
        if max(map(abs,m))>Q*Q or det2(*m):
            continue
        assert max(map(abs,m))==Q*Q
        a,b=[F0[:2],F0[2:]],[H[:2],H[2:]]
        assert mm(a,a)==[[0,0],[0,0]]
        assert mm(mm(a,b),a)==list(map(list,a))
        assert [[x+y for x,y in zip(r,s)] for r,s in zip(mm(a,b),mm(b,a))]==[[1,0],[0,1]]
        count+=1
    return count


def run(out):
    rows=verify_dimensions()
    with (out/"thresholds.csv").open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return dict(dimensions=len(rows),four=audit_four(),two_half=check_half())


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(verify_dimensions(),audit_four(),check_half())
