"""Shared test queries and independent bitwise expansion."""
import numpy as np
from factors import dims

SEEDS=(52813,92761)
METHODS=('blocked','ordinary','cover','reduced')
SIZES=(5,7)
MOD_BITS=(1,3,7)
WARM=3
ROUNDS=21
BATCH=32768
PANELS=('broad','repeated')

def probes(n,seed,panel):
    d,t=dims(n)
    count={'broad':BATCH,'repeated':128}[panel]
    rng=np.random.default_rng(seed+1000*n)
    fields=rng.integers(0,d,size=(count,4),dtype=np.int32)
    # Four groups. Independent, exact, forced mixed cases, and one-bit disagreements.
    fields[1::4,2:]=fields[1::4,:2]
    x=fields[2::4,0]
    opposite=x^(d-1)
    fields[2::4,1]=opposite
    # Swap a nonempty subset of bit positions to force the two banks to cancel.
    changed=rng.integers(1,d,size=len(x),dtype=np.int32)
    fields[2::4,2]=x^changed
    fields[2::4,3]=opposite^changed
    fields[3::4,2:]=fields[3::4,:2]
    fields[3::4,3]^=1
    rng.shuffle(fields,axis=0)
    return np.tile(fields,(BATCH//count,1))

def scores(fields,n):
    # Complete coefficient recurrence for the product over bits of B+x A.
    _,t=dims(n)
    inp=fields.astype(np.int64)
    c=np.zeros((n+1,len(fields)),dtype=np.int64)
    c[0]=1
    for bit in range(n):
        i,j,k,l=((inp>>bit)&1).T
        a=(j-i)*(l-k)
        b=(i==l)&(j==k)
        c[1:bit+2]=b*c[1:bit+2]+a*c[:bit+1]
        c[0]*=b
    return c[t:].sum(0),c[:t].sum(0)

def pairs(fields,d,bank):
    i,j,k,l=fields.T
    return (i*d+j,k*d+l) if bank==0 else (i*d+l,k*d+j)

def target(fields):
    i,j,k,l=fields.T
    return ((i==k)&(j==l)).astype(np.int32)

def arms(q):
    return ['direct','blocked_sparse','majority_formula']+[
        f'{m}_{backend}' for backend in (('byte','packed') if q==1 else ('byte',)) for m in METHODS]
