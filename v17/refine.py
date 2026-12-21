"""Bound the original rule on the hidden instance, then admit two-error rows by a seed cover."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb,log2
from certify import check,print_up,logs,lg,h,table,widths,upper_ratio,Q
from sectors import N,NC,NP,END,B,R,pattern,cost
from fibres import ceilings,selector,A_CAP,B_CAP

SEEDS=1<<32
LOW1=6882
LOW2=10650
HIGH=9176
HEIGHTS=tuple(range(-7,8,2))
SEED_WIDTH=upper_ratio(-1,-1)
SEED_CAP=F(656,1000)
CLASSES=(NC,HIGH,LOW1,LOW2)
PERIOD=255*254


def floor_rule(out):
    """Lower charge of a subset expansion dropping all double rows. No type restriction."""
    full=widths(-7,7)[1]
    b=widths(-7,5)[0]/full
    c=F(NC,N)
    kinds=Counter(pattern(i) for i in range(N))
    rows=[]
    for n in range(1,9):
        for sites in combinations(HEIGHTS,n):
            t=F(sum(cnt for (d,legs),cnt in kinds.items() if d==1 and set(sites)&set(legs)),N)
            a=widths(min(sites),max(sites))[0]/full
            z=F(0)
            if t<=c and (not t or a>=b):
                ell=-b*logs(c)[1]
                case="clean"
            elif t>=c:
                # A down-set has measure at most its uniform measure when biased toward ones.
                ell=min(a,b)-b*logs(c+t)[1]
                case="downset"
            else:
                z=F(round(10**13/(1+2**(float(b/(b-a))*log2(float(c/t))))),10**13)
                z=max(z,F(1,10**13))
                ell=min((b-a)*logs(1-z)[0]-b*logs(c)[1],(b-a)*logs(z)[0]-b*logs(t)[1])
                case="tilt"
            rows.append(dict(sites=" ".join(map(str,sites)),hit=int(t*N),case=case,
                             tilt=str(z),loss_floor_femto=(ell*10**15).__floor__()))
    table(out/"original_rule.csv",rows)
    best=min(rows,key=lambda r:r["loss_floor_femto"])
    check(best["sites"]=="-7 -5" and len(rows)==255)
    upper=cost(F(16058,N),R,B,F(best["tilt"]))["loss_up"]
    check(0<F(upper)-F(best["loss_floor_femto"],10**15)<F(1,10**11))
    return dict(subsets=len(rows),floor_femto=best["loss_floor_femto"],upper=upper,tilt=best["tilt"],
                scope="Original separate charges, raw visible single and clean rows only")


def seed_counts(m):
    """Exact multiplicities over 2^32 seeds including the final incomplete period."""
    from mixed16 import shifts
    check(m in (2,4,8,16,32,64,128,256))
    def total(period,test):
        q,r=divmod(SEEDS,period)
        keep=[test(i) for i in range(period)]
        return sum(keep)*q+sum(keep[:r])
    def two(i):
        a,b=shifts(i)
        return a%m==b%m!=0
    return total(255,lambda i:(1+i)%m!=0),total(PERIOD,two)


def rates(parts,counts):
    """Charge per copy for fixed rational class frequencies."""
    freqs=[F(i,sum(parts)) for i in parts]
    x=sum(freqs[1:])
    check(x<=F(1,2) and sum(freqs)==1)
    sector=sum(q*lg(q*N/p) for q,p in zip(freqs,CLASSES,strict=True) if q)
    seed=sum(q*lg(F(SEEDS,p)) for q,p in zip(freqs[2:],counts,strict=True) if q)
    total=R*h(x)+B*sector+SEED_WIDTH*seed
    return total


def schedule(cnt):
    """Choose a candidate only. The proof checks the rounded frequencies directly."""
    y=[float(p/SEEDS)**float(SEED_WIDTH/B) for p in cnt]
    weights=[HIGH,LOW1*y[0],LOW2*y[1]]
    x=1/(1+(NC/sum(weights))**float(B/(B-R)))
    active=[round(100000*min(x,.5)*p/sum(weights)) for p in weights]
    return (100000-sum(active),*active)


def finite(parts,counts):
    n=sum(parts)
    c,p,l,d=parts
    k=n-c
    subset=selector(n,k)
    good=comb(n,k)*comb(k,p)*comb(k-p,d)*NC**c*HIGH**p*LOW1**l*LOW2**d
    shifts=ceilings((16*n+1)<<(16*n),good)
    eligible=counts[0]**l*counts[1]**d
    # All seed words and all no-test / single / double requirement words.
    seed=ceilings((34*n+1)<<(32*(l+d)),eligible)
    full=ceilings((96784*n+1)<<(32*(l+d)),eligible)
    charge=(A_CAP*subset+B_CAP*shifts+SEED_CAP*seed)/n
    conservative=(A_CAP*subset+B_CAP*shifts+SEED_CAP*full)/n
    return dict(n=n,clean=c,paired=p,low_single=l,low_double=d,active=k,selector_bits=subset,
                high_shift_bits=shifts,seed_shift_bits=seed,all_contexts_seed_bits=full,
                upper=str(charge),loss_up=print_up(charge),full_context_up=print_up(conservative))


def local_check():
    from mixed16 import shifts
    # h,u xor are taken independently at the individual selected sites.
    def enc(high,low):
        return 1+2*((low%4)^(high&1))
    checked=multi=0
    for seed in range(PERIOD):
        a,b=shifts(seed)
        for lo in range(4):
            # High parity just permutes the four residues, but test both.
            for hi in (0,1):
                ok=enc(hi,lo^a)==enc(hi,lo^b)!=enc(hi,lo)
                check(ok==(a%4==b%4!=0))
                checked+=1
                if not ok:
                    continue
                # The other reader is unchanged, with odd factor 7 in this test.
                y,v=7*enc(hi,lo),7*enc(hi,lo^a)
                denominator=Q*((y-v)&-(y-v))
                check(Q<denominator<=4*Q)
                for raw,code,expected in [(Q+Q*Q*(1<<80),y,1),(1-Q*Q,v,0),
                                            (1+Q*Q*(10**62+7),7*enc(hi,lo^b),0),
                                            (-Q*Q*21,1,0)]:
                    value,rem=divmod(raw*(code-v),denominator)
                    check(rem==0 and value%2==expected)
                    multi+=1
    return checked,multi


def run(out):
    check(SEED_WIDTH<SEED_CAP)
    n=Counter()
    for i in range(N):
        d,legs=pattern(i)
        if d==0:
            n["C"]+=1
        elif set(legs)&{-7,-5}:
            n["P" if len(legs)==2 else "L" if d==1 else "D"]+=1
    check(tuple(n[k] for k in "CPLD")==CLASSES and HIGH==NP)
    candidates=[]
    for m in (2,4,8,16,32,64,128,256):
        counts=seed_counts(m)
        parts=schedule(counts)
        value=rates(parts,counts)
        candidates.append(dict(colors=m,single_seeds=counts[0],double_seeds=counts[1],
                          clean=parts[0],paired=parts[1],single=parts[2],double=parts[3],
                          denominator=sum(parts),loss_up=print_up(value)))
    table(out/"residue_schedules.csv",candidates)
    chosen=min(candidates,key=lambda row:F(row["loss_up"]))
    check(chosen["colors"]==4)
    counts=chosen["single_seeds"],chosen["double_seeds"]
    check(counts==(3233857729,802098612))
    block=[finite(parts,counts) for parts in ((271,65,40,24),(338,82,50,30),
                    (677,163,101,59),(1354,327,201,118),(3384,817,503,296),(6767,1634,1007,592))]
    table(out/"two_error.csv",block)
    at_5000=next(r for r in block if r["n"]==5000)
    check(F(at_5000["upper"])==F(14255818,10**7))
    checks,cells=local_check()
    return dict(original=floor_rule(out),best_tested_schedule=chosen,finite_at_5000=at_5000,
            inspected_offset_and_symbol_cases=checks,lifted_cell_checks=cells,
            scope="Same V16 numerical residual and every integral lift. No change to decision inputs.")
