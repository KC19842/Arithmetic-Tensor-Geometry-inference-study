"""Numerical parts of the seven-bit parity bound in SEVEN.md."""
from itertools import combinations
from math import comb
from pathlib import Path
from allocation import bit_rank
from audit import write
from gf2check import parity

def supersets(f):
    return {x for x in range(128) if x&f==f and x!=f}

def run(folder):
    if not __debug__:raise ValueError('Assertions required')
    words=lambda w:[x for x in range(128) if x.bit_count()==w]
    a=words(2)
    b=words(3)
    assert 2*parity(7)==1152
    # Cost of each early assigned set across every one of its supersets.
    assert 4**6>1152
    assert min(len(supersets(x)|supersets(y)|{x,y}) for x,y in combinations(a,2))==48
    assert 48*32>1152 and 2*4**5>1152
    assert min(sum(x&y!=y for x in range(128) if x.bit_count()>=5) for y in a)==13
    assert 4**5+4*(13+comb(7,5)-1)==1156
    assert min(len(supersets(x)) for x in b)==15
    assert min(len(supersets(x)|supersets(y)) for x,y in combinations(b,2))==22
    assert bit_rank([63^(1<<j) for j in range(6)])==6
    assert all(any((x&s)!=s for x in words(6)) for s in words(4))
    # Weight missing four-subsets by their incidences at each size 5,6,7.
    assert sum(comb(7,s) for s in range(5,8))==29
    assert comb(7,4)==35
    def add(x):
        u=0 if x==0 else 15 if x==1 else 22
        h=0 if x<5 else 29*x//35
        return 8*x+8*u-4*h
    rows=[]
    for f in range(36):
        for g in range(36):
            if f==g==0:continue
            lower=1024+add(f)+add(g)
            assert lower>=1152 and ((lower==1152)==(f+g==1))
            if f+g==1:lower+=4
            assert lower>1152
            rows.append(dict(f=f,g=g,total_lower=lower))
    write(folder/'seven.csv',rows)
    print('All',len(rows),'non-majority count pairs excluded under the layer hypotheses.')

if __name__=='__main__':
    run(Path(__file__).resolve().parent/'results')
