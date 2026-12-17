"""Complete fixed-bank modular ranks using the Boolean incidence decomposition."""
from math import comb
from collections import Counter
from functools import lru_cache
import numpy as np
from boolean import decomposition,Q,same,zero

@lru_cache(None)
def gamma(t,r,c):
    # Sum of coefficients of x^s, s>=t, in (x-1)^(r-c)(2x-1)^c
    if c>r:return 0
    return sum((-1)**(r-s)*comb(c,j)*2**j*comb(r-c,s-j)
               for s in range(t,r+1) for j in range(min(s,c)+1))%Q

def valuations(matrix):
    """One entry per nonzero elementary divisor over Z/Q."""
    a=matrix%Q
    out=Counter()
    while np.any(a):
        v=a&-a
        v[v==0]=Q
        i,j=np.unravel_index(v.argmin(),v.shape)
        factor=int(v[i,j])
        out[factor.bit_length()-1]+=1
        a[[0,i]]=a[[i,0]]
        a[:,[0,j]]=a[:,[j,0]]
        row=a[0]*pow(int(a[0,0])//factor,-1,Q)%Q
        col=a[:,0]//factor
        assert row[0]==factor and np.all(a[:,0]%factor==0)
        a=(a[1:,1:]-col[1:,None]*row[None,1:])%Q
    return out

def block_matrix(t,B,offset):
    p=np.cumsum([0]+B.d)
    z=zero(p[-1],p[-1])
    for (i,j),M in B.maps.items():
        if j>=i:
            z[p[j]:p[j+1],p[i]:p[i+1]]=gamma(t,j+offset,i+offset)*M%Q
    return z

def fixed_block(t,m,blocks,powers):
    count=Counter()
    for j,mult in powers[m].items():
        val=valuations(block_matrix(t,blocks[j],(m-j)//2))
        for v,c in val.items():
            count[v]+=mult*c
    return count

def direct_congruence(t,m):
    # Independent congruence method. Signs removed by row/column negations.
    b=m-t
    s=[x for x in range(1<<m) if x.bit_count()<=b]
    return np.array([[1<<((x&y).bit_count()) if (x|y).bit_count()<=b else 0
                      for x in s] for y in s],dtype=np.int64)

def fixed_bank(n,t,blocks,powers):
    count=Counter()
    for m in range(t,n+1):
        val=fixed_block(t,m,blocks,powers)
        mult=comb(n,m)*2**(n-m)
        for v,c in val.items():
            count[v]+=mult*c
    return count

def widths(count):
    return [sum(c for v,c in count.items() if v<q) for q in range(1,8)]

def test():
    if not __debug__:raise RuntimeError('Assertions required')
    blocks,powers=decomposition(21)
    checks=0
    for m in range(1,22):
        for t in range(1,m+1):
            if sum(comb(m,r) for r in range(m-t+1))>512:continue
            via_subsets=valuations(direct_congruence(t,m))
            via_decomp=fixed_block(t,m,blocks,powers)
            assert via_subsets==via_decomp,(t,m,via_subsets,via_decomp)
            checks+=1
    print('Checked small congruence matrices',checks)
    for n in range(1,22,2):
        hist=fixed_bank(n,n//2+1,blocks,powers)
        print(n,widths(hist),dict(hist))

if __name__=='__main__':
    test()
