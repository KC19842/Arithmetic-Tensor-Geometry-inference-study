"""A local filter plus an XOR cover. The sufficient inequality permits any integral lift."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
from certify import (check,lg,div,h,upper_ratio,table,read,print_up,PRIOR,Q,LIMIT)

N=65536
NC=21299
NP=9176
NI=22938-NP
END=(-7,-5,5,7)
SIDES=((-7,5),(-5,7))
C=F(NC,N)
B=upper_ratio(-7,5)
R=upper_ratio(-7,-5)
X=F(1,5)


def pattern(k):
    """Derive sector counts independently of the V16 generator."""
    if k<NC:
        return 0,()
    k-=NC
    if k<NP:
        return 1,SIDES[k&1]
    if k<NP+NI:
        return 1,(END[(k-NP)%4],)
    return 2,(END[(k-NP-NI)%4],)


def original(plan):
    import hidden16
    import mixed16
    check(plan.name=="g256" and plan.bits==96784)
    counts=dict(plan.types)
    check([counts[16,8,k] for k in (65,130,129)]==[10,14,12])
    check(counts[16,8,8]>=8 and NC*2+NP+NI==N)
    # Verify every nonzero single shift and every ordered pair of distinct shifts.
    check({1+i%255 for i in range(255)}==set(range(1,256)))
    shifts={mixed16.shifts(i) for i in range(255*254)}
    check(len(shifts)==255*254 and all(0<i<256 and 0<j<256 and i!=j for i,j in shifts))
    counts=Counter()
    for sector in range(N):
        d,legs=pattern(sector)
        counts[d,legs]+=1
        tag,old=hidden16.kind(sector)
        check(old==legs and d=={"zero":0,"pair":1,"one":1,"two":2}[tag])
        # One representative. The nonzero XOR difference is independent of the low symbol.
        a=sector*251%N
        b=a^sector
        u,v=sector%256,sector//256
        row=hidden16.row(a,b,u,v,sector*65519)
        correct=hidden16.ordered(a,b,u,v)
        check(row[correct]==Q)
        numerical=[w for w,val in row.items() if w!=correct and val%Q!=0]
        check(len(numerical)==d)
        for x in numerical:
            changed=tuple(END[i] for i,(l,r) in enumerate(zip(x,correct,strict=True)) if l!=r)
            check(legs==changed)
    check(sum(d*a for (d,_),a in counts.items())==N)
    return counts


def cost(t,r,b,x):
    cover=b*div(x,C,t)
    activate=r*h(x)
    return dict(active=str(x),visible=str(t),activation_up=print_up(activate),
                cover_up=print_up(cover),loss_up=print_up(cover+activate),
                proves_target=int(cover+activate<LIMIT))


def integer_test():
    """Independent round-number check by integer exponentiation with no logarithm library."""
    check(R<=F(741,1000) and B<=F(945,1000))
    # 5 h(1/5) = log2(5^5/4^4), 5D = log2(N^5 / (NC^4 * 16058 * 2^(5h))).
    # Thus 5000 loss <= log2((N^5/(NC^4*16058))^945 * (4^4/5^5)^204).
    top=(N**5)**945 * (4**4)**204
    bottom=(NC**4*16058)**945 * (5**5)**204
    check((bottom<<7310)<top<(bottom<<7311))
    return "7311/5000"


def powers():
    rows=[]
    for n in (5,50,100,200,400,800,1200,1600,2400,3200,6400):
        k=n//5
        valid=comb(n,k)*NC**(n-k)*16058**k
        # The shifts need cover N^n sector words only. ln(N) < 16.
        translates=((1+16*n)*N**n+valid-1)//valid
        selectors=sum(comb(n,j) for j in range(k+1))
        evaluations=n*((1<<48)-1)+1
        bits=lambda z:(z-1).bit_length()
        a,b,i=map(bits,(translates,selectors,evaluations))
        value=F(945*a+741*(b+i),1000*n)
        rows.append(dict(n=n,k=k,cover_bits=a,activation_bits=b,interpolation_bits=i,
                         upper=str(value),loss_up=print_up(value),proves_target=int(value<LIMIT)))
    check(next(r for r in rows if r["n"]==1600)["upper"]=="59979/40000")
    return rows


def run(plan,out):
    counts=original(plan)
    prior={r["heights"]:r for r in read(PRIOR/"results/hidden_subsets.csv")}
    rows=[]
    for j in range(1,5):
        for U in combinations(END,j):
            tag=" ".join(map(str,U))
            visible=sum(num for (d,legs),num in counts.items() if d==1 and set(U).intersection(legs))
            r=upper_ratio(min(U),max(U))
            old=prior[tag]
            check(int(old["hit_one"])==visible and F(old["activation_lower"])>LIMIT)
            rows.append(dict(sites=tag,hit=visible,width_up=print_up(r),
                             v16_activation_lower=old["activation_lower"],
                             **cost(F(visible,N),r,B,X)))
    check(len(rows)==len(prior)==15)
    table(out/"subsets.csv",rows)
    left=next(r for r in rows if r["sites"]=="-7 -5")
    check(left["hit"]==NP+6882==16058)
    t=F(16058,N)
    controls=[]
    for tag,r,b,x in [
            ("clean_only",R,B,F()),("full_cover",R,F(1),X),
            ("full_activation",F(1),B,X),("both_full",F(1),F(1),X),
            ("both_local",R,B,X),("both_local_refined",R,B,F(533,2500))]:
        controls.append(dict(test=tag,**cost(t,r,b,x)))
    check([r["proves_target"] for r in controls]==[0,0,0,0,1,1])
    table(out/"controls.csv",controls)
    lo,hi=0,16058
    while hi-lo>1:
        mid=(lo+hi)//2
        if cost(F(mid,N),R,B,X)["proves_target"]:
            hi=mid
        else:
            lo=mid
    check(cost(F(hi,N),R,B,X)["proves_target"] and not cost(F(lo,N),R,B,X)["proves_target"])
    finite=powers()
    table(out/"finite.csv",finite)
    return dict(sectors=N,clean=NC,one=NP+NI,two=NC,paired=NP,group=354,assignment_bits=plan.bits,
                selector_sites=[-7,-5],visible_one=16058,successes=sum(r["proves_target"] for r in rows),
                five_part_type=left["loss_up"],refinement=controls[-1]["loss_up"],
                fixed_type_sufficient_count=hi,integer_bound=integer_test(),
                finite_at_1600=next(r["loss_up"] for r in finite if r["n"]==1600),
                assumption="V16 hidden numerical pattern or the stated sector visibility conditions",
                all_integral_lifts=True,applied_to_unrestricted_panel=False)
