"""Exact one-decoder tests for products of reciprocal two-symbol blocks."""
from itertools import product
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(1,str(ROOT/"separability"))
from io_utils import save
from bounds import lg

Q_BITS = 26
Q = 1 << Q_BITS
D = 16


def stagger(m,q=Q_BITS):
    return tuple(q << i for i in range(m))


def exponents(m,b,low):
    """Increasing sequences with total at most b."""
    if not m:
        yield ()
        return
    for x in range(low,(b-m*(m-1)//2)//m+1):
        for tail in exponents(m-1,b-x,x+1):
            yield (x,)+tail


def spaced(e,q):
    subs = sorted(sum(v for i,v in enumerate(e) if mask>>i&1) for mask in range(1<<len(e)))
    return all(b-a>=q for a,b in zip(subs,subs[1:]))


@lru_cache(None)
def power_decodes(e,q):
    # Round to nearest with halves upward. Test an actual scalar.
    x = F(2)**e
    return ((x+F(1,2)).__floor__()%(1<<q))==0


def directly(e,q):
    for choice in product((-1,0,1),repeat=len(e)):
        if any(choice) and not power_decodes(sum(a*b for a,b in zip(e,choice)),q):
            return False
    return True


def search(out):
    rows = []
    for q in (2,3,5):
        for m in range(1,6 if q==2 else 5):
            limit = sum(stagger(m,q))+2
            inferred = sum(stagger(m,q))
            winners = []
            checked = 0
            for e in exponents(m,limit,q):
                checked += 1
                good = directly(e,q)
                assert good == spaced(e,q)
                if good:
                    winners.append(e)
            best = min(map(sum,winners))
            optima = [e for e in winners if sum(e)==best]
            assert optima == [stagger(m,q)] and best==inferred
            rows.append(dict(q=q,m=m,b_limit=limit,tuples=checked,feasible=len(winners),
                min_b=best,optima=len(optima),exponents=" ".join(map(str,optima[0]))))
    save(out/"search.csv",rows)
    return dict(settings=len(rows),tuples=sum(r["tuples"] for r in rows))


def mass(e,d):
    # A diagonal choice contributes d terms. Each signed nonzero choice
    # contributes one. Store the full tensor's exponent histogram.
    v = Counter({0:1})
    for u in e:
        z = Counter()
        for old,n in v.items():
            z[old] += d*n
            z[old+u] += n
            z[old-u] += n
        v = z
    assert sum(v.values())==(d+2)**len(e)
    return v


def density(out):
    rows = []
    for m in range(1,10):
        for tag,seq in (("equal",(Q_BITS,)*m),("stagger",stagger(m)),("guard",stagger(m,Q_BITS+1))):
            v = mass(seq,D)
            total = D**m
            bad = v[0]-total
            assert all(t==0 or abs(t)>=Q_BITS for t in v)
            assert (bad==0) == (tag!="equal" or m==1)
            assert all(v[-t]==n for t,n in v.items())
            k = sum(n << (2*(sum(seq)+t)) for t,n in v.items() if t<0)
            eps2 = F(k,total << (2*sum(seq)))
            if tag != "equal":
                assert all(n*(D-1)<=total for t,n in v.items() if t)
                assert eps2 <= F(1,(D-1)*((1<<(2*seq[0]))-1))
                assert (eps2<=F(1,D*Q*Q))==(tag=="guard" or m==1)
            rows.append(dict(m=m,recipe=tag,b=sum(seq),nonzero=sum(v.values()),target=total,
                wrong_after_decoding=bad,distinct_exponents=len(v),
                small_energy_times_Q2=format(float(eps2*Q*Q),".12f"),
                meets_local_target=int(not bad and eps2<=F(1,D*Q*Q))))
    save(out/"density.csv",rows)
    return len(rows)


def scale(n):
    # Determine decimal length with an independent exact power check.
    k = int((n.bit_length()-1)/float(lg(10)[0]))+1
    if n>=10**k:
        k += 1
    assert 10**(k-1) <= n < 10**k
    return k,n//(10**max(0,k-8))


def scaling(out):
    rows = []
    for m in (1,2,3,4,5,10,11,16,32,64,351,3024,5976,221136):
        b=Q_BITS*((1<<m)-1)
        digits,prefix=scale(b)
        rows.append(dict(m=m,q=Q_BITS,exact_min_b=str(b) if digits<=1000 else "",
                         decimal_digits=digits,leading_digits=prefix))
    save(out/"precision.csv",rows)
    return len(rows)
