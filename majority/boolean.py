"""Factor the Boolean lattice incidence maps into small simultaneous blocks.

Uses grade-preserving changes of basis over Z/128, checked at every step.
There is no claim of irreducibility; finding fewer splits only makes the
remaining matrices larger. All ranks refer to fixed modular banks.
"""
import numpy as np
from collections import Counter
from math import comb
from functools import lru_cache

Q=128
def zero(m,n): return np.zeros((m,n),dtype=np.int64)
def eye(n): return np.eye(n,dtype=np.int64)
def same(x,y): return not np.any((x-y)%Q)

def pivots(A):
    """Find row and column subsets giving an invertible minor modulo 2."""
    data=np.packbits(A.astype(np.uint8)&1,axis=1,bitorder='little')
    basis={}
    rows=[]
    for i,r in enumerate(data):
        val=int.from_bytes(r.tobytes(),'little')
        while val:
            c=val.bit_length()-1
            if c not in basis:
                basis[c]=val
                rows.append(i)
                break
            val^=basis[c]
        if len(rows)==A.shape[1]:break
    return rows,list(basis)

def inv(A):
    n=len(A)
    B=np.concatenate([A,eye(n)],1)%Q
    for i in range(n):
        j=i+int(np.flatnonzero(B[i:,i]&1)[0])
        B[[i,j]]=B[[j,i]]
        B[i]=B[i]*pow(int(B[i,i]),-1,Q)%Q
        rows=np.flatnonzero(B[:,i])
        rows=rows[rows!=i]
        B[rows]=(B[rows]-B[rows,i,None]*B[i])%Q
    assert np.array_equal(B[:,:n],eye(n))
    return B[:,n:]

def kernel(A):
    # Homogeneous solutions discovered using an odd minor. Always check the
    # remaining equations. Missing a generator only loses a possible split.
    rows,cols=pivots(A)
    free=[i for i in range(A.shape[1]) if i not in cols]
    if not free:return []
    selected=A[rows,:]
    res=zero(A.shape[1],len(free))
    res[free]=eye(len(free))
    res[cols]=-inv(selected[:,cols])@selected[:,free]%Q
    return [v for v in res.T if not np.any((A@v)%Q)]

class Block:
    """maps[i,j] is the transformation from grade i to grade j."""
    def __init__(self,dims,maps):
        self.d=list(dims)
        self.n=len(self.d)-1
        self.maps=maps
    def dim(self,i):
        return self.d[i] if 0<=i<=self.n else 0
    def get(self,i,j):
        if 0<=i<=self.n and 0<=j<=self.n:return self.maps[i,j]
        return zero(self.dim(j),self.dim(i))
    def shift(self,k):
        assert k>=0
        n=self.n+2*k
        return Block([0]*k+self.d+[0]*k,
                     {(i,j):self.get(i-k,j-k) for i in range(n+1) for j in range(n+1)})
    def tensor(self):
        # Append one bit. For i<j use inclusion. For i>j use reverse inclusion.
        n=self.n+1
        dims=[self.dim(i)+self.dim(i-1) for i in range(n+1)]
        maps={}
        for i in range(n+1):
            for j in range(n+1):
                M=zero(dims[j],dims[i])
                a,b=self.dim(i),self.dim(j)
                M[:b,:a]=self.get(i,j)
                M[b:,a:]=self.get(i-1,j-1)
                if i<j:M[b:,:a]=self.get(i,j-1)
                if i>j:M[:b,a:]=self.get(i-1,j)
                maps[i,j]=M
        return Block(dims,maps)
    def restrict(self,U,V):
        return Block([u.shape[1] for u in U],
                     {(i,j):V[j]@M@U[i]%Q for (i,j),M in self.maps.items()})

def hom(A,B):
    """Search for grade-preserving intertwiners A -> B."""
    offsets=np.cumsum([0]+[u*v for u,v in zip(A.d,B.d)])
    eqs=[]
    for (i,j),M in A.maps.items():
        k=abs(i-j)
        if k==0 or (k&(k-1)) or not A.d[i]*B.d[j]:continue
        E=zero(A.d[i]*B.d[j],offsets[-1])
        E[:,offsets[i]:offsets[i+1]]=np.kron(B.get(i,j),eye(A.d[i]))
        E[:,offsets[j]:offsets[j+1]]=-np.kron(eye(B.d[j]),M.T)
        eqs.append(E)
    if offsets[-1]==0:return []
    matrix=np.concatenate(eqs) if eqs else zero(0,offsets[-1])
    answer=[]
    for x in kernel(matrix):
        X=[x[offsets[i]:offsets[i+1]].reshape(B.d[i],A.d[i]) for i in range(A.n+1)]
        if all(same(B.get(i,j)@X[i],X[j]@M) for (i,j),M in A.maps.items()):
            answer.append(X)
    return answer

def split(T,P):
    # Seek an inclusion U and retraction V. Then the complement is ker(V).
    ins=hom(P,T)
    if not ins:return None
    outs=hom(T,P)
    for U in ins:
        for W in outs:
            if any(len(pivots(w@u)[0])<u.shape[1] for w,u in zip(W,U)):continue
            V=[inv(w@u%Q)@w%Q for w,u in zip(W,U)]
            L,R=[],[]
            for u,v,n in zip(U,V,T.d):
                proj=(eye(n)-u@v)%Q
                ri,ci=pivots(proj)
                l=proj[:,ci]
                r=inv(l[ri,:])@proj[ri,:]%Q
                assert same(u@v+l@r,eye(n))
                assert same(np.concatenate([v,r])@np.concatenate([u,l],1),eye(n))
                L.append(l)
                R.append(r)
            C=T.restrict(L,R)
            for (i,j),M in T.maps.items():
                # Verify exact simultaneous direct sum for every incidence map.
                assert same(M,U[j]@P.get(i,j)@V[i]+L[j]@C.get(i,j)@R[i])
            return C
    return None

def decomposition(maxbits,verbose=False):
    if not __debug__:raise RuntimeError('Assertions required')
    blocks=[Block([1],{(0,0):eye(1)})]
    products=[]
    powers=[Counter({0:1})]
    for n in range(1,maxbits+1):
        T=blocks[-1].tensor()
        pieces=Counter({n:1})
        for j in range(n-2,-1,-2):
            P=blocks[j].shift((n-j)//2)
            while True:
                C=split(T,P)
                if C is None:break
                T=C
                pieces[j]+=1
        products.append(pieces)
        blocks.append(T)
        power=Counter()
        for j,k in powers[-1].items():
            for l,v in products[j].items():
                power[l]+=k*v
        powers.append(power)
        assert all(sum(k*blocks[j].dim(i-(n-j)//2) for j,k in power.items())==comb(n,i)
                   for i in range(n+1))
        if verbose:print(n,sum(T.d),dict(pieces),T.d,flush=True)
    return blocks,powers

if __name__=='__main__':
    decomposition(21,True)
