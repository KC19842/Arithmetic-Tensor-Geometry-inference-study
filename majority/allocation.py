"""Small exhaustive checks of the bound for arbitrary allocations of product terms."""
from math import comb, factorial
from itertools import permutations
from pathlib import Path
from audit import write

def bit_rank(rows):
    basis={}
    for value in rows:
        while value:
            j=value.bit_length()-1
            if j not in basis:
                basis[j]=value
                break
            value^=basis[j]
    return len(basis)

def fixed_width(n,assigned):
    # After the active-coordinate congruence, a parity block has a single
    # nonzero term per pair of disjoint sets, chosen by the remaining slots.
    width=0
    for active in range(1<<n):
        masks=[x for x in range(1<<n) if x&active==x]
        matrix=[sum(1<<i for i,y in enumerate(masks)
                    if x&y==0 and (active^(x|y)) in assigned) for x in masks]
        width+=bit_rank(matrix)*(1<<(n-active.bit_count()))
    return width

def weighted(n,k):
    if k>n:return 0
    return (1<<(n-k))*sum(comb(n,a) for a in range(k,n+1))

def cost(n,k):
    return weighted(n,k)+weighted(n,n-k+1)

def check(n,symmetric):
    universe=set(range(1<<n))
    chains=[]
    for p in permutations(range(n)):
        chain=[0]
        for bit in p:chain.append(chain[-1]|1<<bit)
        chains.append(chain)
    t=(n+1)//2
    floor=1<<(2*n-t)
    assert floor==min(cost(n,k) for k in range(n+2))
    tested=1<<((n+1) if symmetric else (1<<n))
    best=None
    for assignment in range(tested):
        first={s for s in universe if assignment>>(s.bit_count() if symmetric else s)&1}
        last={(1<<n)-1-s for s in universe-first}
        total=fixed_width(n,first)+fixed_width(n,last)
        value=sum(cost(n,next((k for k,s in enumerate(chain) if s in first),n+1))
                  for chain in chains)
        assert total*factorial(n)>=value>=floor*factorial(n)
        best=total if best is None else min(best,total)
    return dict(n=n,scope='symmetric' if symmetric else 'arbitrary',tested=tested,
                best_total=best,lower_bound=floor)

def run(folder):
    rows=[check(1,False),check(3,False),check(5,True)]
    write(folder/'allocations.csv',rows)
    print(rows)

if __name__=='__main__':
    run(Path(__file__).resolve().parent/'results')
