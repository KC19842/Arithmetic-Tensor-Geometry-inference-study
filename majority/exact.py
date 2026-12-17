"""Post-protocol exact channel counts for each fixed modular majority bank."""
from collections import Counter
from math import comb
from pathlib import Path
import csv
import numpy as np
from fractions import Fraction
from boolean import decomposition
from fixed_ranks import (fixed_bank, fixed_block, valuations, widths, direct_congruence,
                         block_matrix)
from gf2check import parity,block_rank,_rank
from factors import count,ordinary,cover,block,reduce_block,multiplicity
from bounds import Proposal,conventional,feng
from certificates import witness
from audit import write

def W(n,t):
    return sum(comb(2*n,j) for j in range(max(0,n+t),2*n+1))

def check():
    if not __debug__:raise ValueError('Enable assertions')
    basis,powers=decomposition(21)
    assert max(sum(b.d) for b in basis)==64
    checks=0
    for m in range(1,22):
        for t in range(1,m+1):
            if count(m,m-t)>512:continue
            v=fixed_block(t,m,basis,powers)
            assert v==valuations(direct_congruence(t,m))
            assert v==Counter(reduce_block(block(m,m-t),7)[2])
            checks+=1
    assert checks==87
    for a in range(1,11):
        for p in range(a+1):
            assert block_rank(a,p)==_rank((1,)*a,p)
    return basis,powers

def perturbed(n,basis,powers):
    # Split the same terms by 0,z,1-z,1 on the four regions.
    # In either bank, the filter is z*tail(t-1)+(1-2z)*tail(t)+z*tail(t+1).
    t=n//2+1
    batch=[]
    for a in range(t-1,n+1):
        for j,amount in powers[a].items():
            get=lambda h:block_matrix(h,basis[j],(a-j)//2)
            base=get(t)
            change=get(t-1)+get(t+1)-2*base
            batch.append((multiplicity(n,a)*amount,base,change))
    all_weights=[]
    for z in range(128):
        hist=Counter()
        for freq,base,change in batch:
            for v,c in valuations(base+z*change).items():
                hist[v]+=freq*c
        all_weights.append(widths(hist))
    # Reducing z modulo 2^q must give exactly the same widths there.
    for q in range(1,8):
        for z in range(128):
            assert all_weights[z][q-1]==all_weights[z%(1<<q)][q-1]
    return all_weights

def run(folder):
    basis,powers=check()
    data=[]
    per_block=[]
    for n in range(3,22,2):
        t=n//2+1
        fixed=widths(fixed_bank(n,t,basis,powers))
        assert fixed[0]==parity(n)
        assert fixed==sorted(fixed)
        assert sum(multiplicity(n,a)*count(a,(a-t)//2) for a in range(t,n+1))==W(n,t)
        total_floor=1<<(2*n-t)
        for a in range(t,n+1):
            val=fixed_block(t,a,basis,powers)
            assert val[0]==block_rank(a,a-t)
            per_block.append(dict(n=n,active=a,multiplicity=multiplicity(n,a),
                                  **{f'pivot_{v}':val[v] for v in range(7)}))
        for q,k in enumerate(fixed,1):
            assert W(n,t)<=3*k and k<=2*W(n,t-q+1)
            cap=sum(multiplicity(n,a)*cover(a,a-t,q)[0] for a in range(t,n+1))
            assert k<=cap<=ordinary(n)
            proposal=Proposal(n,k,k,0,q,Fraction(0))
            assert not (conventional(proposal) or feng(proposal) or witness(proposal))
            data.append(dict(n=n,q=q,blocked=1<<(2*n-2),ordinary=ordinary(n),cover=cap,
                fixed_minimum=k,parity=parity(n),symmetric_floor=(W(n,t)+5)//6,
                arbitrary_total_floor=total_floor,rank_reject=0,rectangle_reject=0,support_reject=0))
    write(folder/'fixed.csv',data)
    write(folder/'fixed_blocks.csv',per_block)
    # An exploratory one-parameter countercheck to universal optimality.
    vals=perturbed(21,basis,powers)
    assert vals[0]==fixed
    weights=[]
    for q in range(1,8):
        for z in range(1<<q):
            weights.append(dict(n=21,q=q,z=z,width=vals[z][q-1]))
        best=min((r['width'],r['z']) for r in weights if r['q']==q)
        print(q,fixed[q-1],best)
    write(folder/'perturbations.csv',weights)
    layers=[dict(n=n,block_size=sum(basis[n].d),full_dimension=1<<n,
                 copies=' '.join(f'{j}x{m}' for j,m in sorted(powers[n].items())))
            for n in range(22)]
    write(folder/'decomposition.csv',layers)

if __name__=='__main__':
    run(Path(__file__).resolve().parent/'results')
