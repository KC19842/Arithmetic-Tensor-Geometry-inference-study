"""Exact integer references for the two-bank family. NumPy only."""
from fractions import Fraction
import numpy as np

N_BITS = 21
BATCH, STEPS = 64,8
SEEDS = (30491,71707)
PANELS = ('identical','partial','related','random','collision')
METHODS = ('direct','banks','fold_direct','fold_banks')
TOL = Fraction(1,1024)
WARM,ROUNDS = 3,21


def room(n,eps=TOL):
    if not (2<=n<=30 and isinstance(eps,Fraction) and 0<=eps<1):
        raise ValueError('Use 2..30 bits and an exact fraction in [0,1).')
    return int((eps * (1<<n))**2 // 8)


def min_width(n,eps):
    return (1<<(2*n-2)) - room(n,eps)


def key(i,j,h,r):
    """Map two high labels to one bank channel. Each argument is already shifted."""
    half=h//2
    size=h*h
    if not 0<=r<=size//2:
        raise ValueError('Fold count outside construction')
    base=j*half + i%half
    return base + (size//2)*((i>=half) & (base<size//2-r))


def sparse(fields,n,folds=0):
    i,j,k,l=np.moveaxis(np.asarray(fields,dtype=np.int64),-1,0)
    h=1<<(n-1)
    a,b,c,e=i&1,j&1,k&1,l&1
    first=(b-a)*(e-c)*(key(i//2,j//2,h,folds)==key(k//2,l//2,h,folds))
    second=((a==e)&(b==c)&(key(i//2,l//2,h,folds)==key(k//2,j//2,h,folds)))
    raw=-127*(first+second)
    return (raw+64)%128-64


def direct(fields,n,folds=0):
    i,j,k,l=np.moveaxis(np.asarray(fields,dtype=np.int64),-1,0)
    h=1<<(n-1)
    slot=(j//2)*(h//2)+(i//2)%(h//2)
    return ((j==l)&((i==k)|(((i^k)==h)&(slot>=h*h//2-folds)))).astype(np.int64)


def dense(n,r):
    """Construct four explicit factor arrays. Only for the small exhaustive checks."""
    if n not in (2,3,4):
        raise ValueError('Dense test restricted to small examples')
    d=1<<n
    h=d//2
    u,v=np.indices((d,d),dtype=np.int64)
    keys=key(u//2,v//2,h,r)
    table=np.eye(h*h-r,dtype=np.int32)
    E=table[keys]*(((v&1)-(u&1))[...,None]).astype(np.int32)
    C=table[keys]*(((u&1)==(v&1))[...,None]).astype(np.int32)
    A=(-127*E).reshape(d*d,-1)
    B=E.reshape(d*d,-1)
    D=C.transpose(1,0,2).reshape(d*d,-1)
    bank1=(A@B.T).reshape((d,)*4)
    bank2=((-127*C.reshape(d*d,-1))@D.T).reshape((d,)*4).transpose(0,2,3,1)
    raw=bank1+bank2
    return (raw+64)%128-64, int(((bank1!=0)&(bank2!=0)&(raw==0)).sum())


def stress_fields(n,r):
    """All low patterns on both sides of the first folded slot."""
    h=1<<(n-1)
    mid=h*h//2
    high=[]
    for t in sorted({0,mid-r-1,mid-r,mid-1}):
        if not 0<=t<mid:continue
        J,I=divmod(t,h//2)
        for u in [I,I+h//2]:
            for v in [I,I+h//2]:
                high.extend([[u,J,v,J],[u,J,v,(J+1)%h]])
    low=np.indices((2,)*4).reshape(4,-1).T
    return (2*np.asarray(high,dtype=np.int64)[:,None,:]+low[None,:,:]).reshape(-1,4)


def stream(seed,panel,labels):
    """Return test image indices [steps, batch, 4, 7] and intended field values."""
    rng=np.random.default_rng(seed+1009*PANELS.index(panel))
    h=1<<(N_BITS-1)
    d=2*h
    values=rng.integers(0,d,size=(STEPS,BATCH,4),dtype=np.int64)
    if panel=='collision':
        r=room(N_BITS)
        slot=h*h//2-r+rng.integers(r,size=(STEPS,BATCH))
        i=2*(slot%(h//2))+rng.integers(2,size=slot.shape)
        j=2*(slot//(h//2))+rng.integers(2,size=slot.shape)
        values=np.stack([i,j,i^h,j],axis=-1)
    elif panel!='random':
        values[:,:,2:]=values[:,:,:2]
        values[:,1::2,2]^=1
    digits=(values[...,None]//(10**np.arange(6,-1,-1)))%10
    indices=np.empty_like(digits)
    for digit in range(10):
        mask=digits==digit
        indices[mask]=rng.choice(np.flatnonzero(labels==digit),int(mask.sum()))
    if panel in ('identical','partial','collision'):
        shared=digits[:,:,:2]==digits[:,:,2:]
        indices[:,:,2:]=np.where(shared,indices[:,:,:2],indices[:,:,2:])
    if panel=='identical':
        indices[1:]=indices[0]
        values[1:]=values[0]
    if panel=='partial':
        indices[1:,:BATCH//2]=indices[0,:BATCH//2]
        values[1:,:BATCH//2]=values[0,:BATCH//2]
    assert np.array_equal(labels[indices],(values[...,None]//(10**np.arange(6,-1,-1)))%10)
    return indices,values
