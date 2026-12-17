"""Exact constructions for the two-bank equality tensor. See MATH.md."""
import itertools as it
from functools import lru_cache
from math import comb
import numpy as np

LIMIT=512

def dims(n):
    if type(n)!=int or n<1 or n%2!=1:
        raise ValueError('Expected a positive odd number of bits')
    return 1<<n,(n+1)//2

def subsets(a,p):
    return [sum(1<<j for j in subset) for b in range(p+1)
            for subset in it.combinations(range(a),b)]

def count(a,p):
    return sum(comb(a,k) for k in range(min(p,a)+1))

def multiplicity(n,a):
    return comb(n,a)*(1<<(n-a))

def ordinary(n):
    d,t=dims(n)
    return sum(comb(n,s)*3**(n-s) for s in range(t,n+1))

def cover(a,p,q):
    # p=a-t. The top left strip and then the remaining left columns.
    size=count(a,p)
    result=(size,p,-1)
    for rows in range(-1,p):
        cols=min(p,p+q-2-rows)
        trial=count(a,rows)+count(a,cols)
        if trial<result[0]:
            result=(trial,rows,cols)
    return result

@lru_cache(None)
def block(a,p):
    if not 0<=p<=a or count(a,p)>LIMIT:raise ValueError('Block outside explicit limit')
    masks=subsets(a,p)
    data=[[(-1)**((x^y).bit_count()) * (1<<(x&y).bit_count())
           if (x|y).bit_count()<=p else 0 for y in masks] for x in masks]
    return np.asarray(data,dtype=np.int64)

def reduce_block(A,q):
    """Outer product elimination modulo 2^q. No division by non-units in the ring."""
    modulus=1<<q
    work=np.array(A,dtype=np.int64)%modulus
    rows=np.arange(work.shape[0])
    cols=np.arange(work.shape[1])
    left=np.zeros_like(work)
    right=np.zeros_like(work)
    vals=[]
    while work.size:
        power=work&(-work)
        power[power==0]=modulus
        i,j=np.unravel_index(power.argmin(),work.shape)
        g=int(power[i,j])
        if g==modulus:break
        u=int(work[i,j])//g
        col=work[:,j].copy()
        row=((work[i,:]//g)*pow(u,-1,modulus//g))%(modulus//g)
        h=len(vals)
        vals.append(g.bit_length()-1)
        left[rows,h]=col
        right[cols,h]=row
        work=(work-col[:,None]*row)%modulus
        assert not work[i].any() and not work[:,j].any()
        rows=np.delete(rows,i)
        cols=np.delete(cols,j)
        work=np.delete(np.delete(work,i,axis=0),j,axis=1)
    k=len(vals)
    assert vals==sorted(vals)
    return left[:,:k],right[:,:k],tuple(vals)

@lru_cache(None)
def pieces(a,p,q,method):
    A=block(a,p)
    size=len(A)
    eye=np.eye(size,dtype=np.int64)
    if method=='ordinary':
        return eye,A.T,()
    if method=='cover':
        k,r,c=cover(a,p,q)
        x,y=count(a,r),count(a,c)
        L=np.concatenate([eye[:,:x],A[:,:y]],axis=1)
        L[:x,x:]=0
        R=np.concatenate([A[:x].T,eye[:,:y]],axis=1)
        assert x+y==k
        return L,R,()
    if method=='reduced':
        return reduce_block(A,q)
    raise ValueError(method)

def plan(n,q):
    d,t=dims(n)
    if type(q)!=int or not 1<=q<=7:raise ValueError('Expected 1..7 bits')
    parts=[]
    for a in range(t,n+1):
        p=a-t
        cvr=cover(a,p,q)[0]
        width=count(a,p)
        exact=width<=LIMIT
        if exact:
            L,R,vals=pieces(a,p,q,'reduced')
            k=len(vals)
            assert k<=cvr
            assert np.all((L@R.T-block(a,p))%(1<<q)==0)
        else:
            vals=()
            k=cvr
        parts.append(dict(n=n,q=q,active=a,multiplicity=multiplicity(n,a),ordinary=width,
                          cover=cvr,reduced=k,exact=int(exact),valuations=' '.join(
                          str(vals.count(s)) for s in range(q)) if exact else ''))
    sums={m:sum(r[m]*r['multiplicity'] for r in parts) for m in ('ordinary','cover','reduced')}
    assert sums['ordinary']==ordinary(n)
    return dict(n=n,q=q,blocked=d*d//4,**sums,exact=int(all(r['exact'] for r in parts))),parts

def centered(array,q):
    h=1<<(q-1)
    return ((array+h)%(2*h)-h).astype(np.int8)

def basis(bank):
    if bank==0:
        return np.array([[0,0,1,0],[1,1,0,0],[-1,0,0,0],[0,0,0,1]],dtype=np.int16)
    return np.array([[1,1,0,0],[0,0,1,0],[0,0,0,1],[1,0,0,0]],dtype=np.int16)

def to_original(M,n,bank):
    # Each dimension has local coordinates 00,01,10,11 after the basis change.
    U=basis(bank)
    width=M.shape[1]
    A=M.reshape((4,)*n+(width,))
    for i in range(n):
        local=np.moveaxis(A,i,0)
        prev=local.copy()
        for j in range(4):
            use=np.flatnonzero(U[j])
            local[j]=U[j,use[0]]*prev[use[0]]
            for k in use[1:]:
                local[j]+=U[j,k]*prev[k]
    order=list(range(0,2*n,2))+list(range(1,2*n,2))+[2*n]
    return A.reshape((2,)*(2*n)+(width,)).transpose(order).reshape(4**n,width)

def build(n,q,method,bank):
    """Return L[x*d+y,h] and R[x*d+y,h], both integer bytes."""
    if n not in (3,5,7) or bank not in (0,1) or not 1<=q<=7:
        raise ValueError('Explicit factors use n=3,5,7, q=1..7, bank=0 or 1')
    d,t=dims(n)
    if method=='blocked':
        # The V3 exact factor array. Its raw scale -127 is 1 modulo every tested modulus.
        x,y=np.indices((d,d)).reshape(2,-1)
        ix=(x//2)*(d//2)+(y//2)
        values=((y&1)-(x&1)) if bank==0 else ((x&1)==(y&1)).astype(int)
        L=np.zeros((d*d,d*d//4),dtype=np.int8)
        L[np.arange(d*d),ix]=values
        return L,L
    w=sum(multiplicity(n,a)*pieces(a,a-t,q,method)[0].shape[1] for a in range(t,n+1))
    L=np.zeros((d*d,w),dtype=np.int16)
    R=np.zeros_like(L)
    start=0
    for a in range(t,n+1):
        p=a-t
        U,V,_=pieces(a,p,q,method)
        size=U.shape[1]
        indices=subsets(a,p)
        for active in it.combinations(range(n),a):
            others=[i for i in range(n) if i not in active]
            offset=np.array([sum(4**b for j,b in enumerate(active) if bits>>j&1)
                             for bits in indices])
            for fixed in it.product((2,3),repeat=n-a):
                rows=offset+sum(x*4**b for x,b in zip(fixed,others))
                L[rows,start:start+size]=U
                R[rows,start:start+size]=V
                start+=size
    assert start==w
    def finish(A):
        M=to_original(A,n,bank)
        if method=='ordinary':
            assert np.max(np.abs(M))<128
            return M.astype(np.int8)
        return centered(M,q)
    return finish(L),finish(R)

def entry(fields,n):
    """Evaluate both ordinary majority sums by a binomial tail, without factor arrays."""
    _,threshold=dims(n)
    i,j,k,l=map(int,fields)
    A=(i^j)&(k^l)
    B=((1<<n)-1)^((i^l)|(j^k))
    if A|B!=(1<<n)-1:return (0,0)
    mixed=(A&B).bit_count()
    h=threshold-(A&~B).bit_count()
    if mixed==0:return (int(h<=0),int(h>0))
    first=(-1)**h*comb(mixed-1,h-1) if 1<=h<=mixed else 0
    return first,-first
