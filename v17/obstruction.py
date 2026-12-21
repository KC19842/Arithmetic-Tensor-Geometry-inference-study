"""A limitation of the fixed-reader subset filter and separate label covers."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import log2
from certify import check,Q,table,logs,lg,widths,read,PRIOR,LIMIT,print_up
from sectors import NC,NP,NI,N,END
from fibres import NV,NO

HEIGHTS=tuple(range(-7,8,2))
C=F(NC,N)


def groups(s):
    """Affected legs for each off-target cell on a fresh, full-width 16-bit control label."""
    if s<NC:
        return ()
    z=s-NC
    if z<NP:
        return ((-7,5),) if z%2==0 else ((-5,7),)
    if z<NP+NI:
        return ((END[z%4],),)
    return ((-7,),(7,))


def explicit(s):
    # A low bit on the X label has copies at -7 and +5. Y has copies at -5 and +7.
    # Each tuple specifies which copies to flip from any correct word. XOR is bijective.
    return tuple(sum(1<<END.index(i) for i in sites) for sites in groups(s))


def burden(c,t,r):
    """Prove c <= 2^-ell (1-z)^(1-r), t <= 2^-ell z^(1-r) by rational log bounds."""
    if not t:
        return F(0),-logs(c)[1]
    if r==1:
        return F(1,2),-logs(max(c,t))[1]
    trial=1/(1+2**((log2(float(c))-log2(float(t)))/float(1-r)))
    z=F(max(1,min(10**12-1,round(10**12*trial))),10**12)
    ell=min((1-r)*logs(1-z)[0]-logs(c)[1],(1-r)*logs(z)[0]-logs(t)[1])
    return z,ell


def run(plan,out):
    # A different controlling variable. It is never touched by an off-target change.
    m=dict(plan.types)
    check(plan.name=="g256" and min(m[16,8,i] for i in (65,129,130))>=4)
    kinds=Counter()
    energy=0
    for s in range(N):
        e=explicit(s)
        check(len(set(e))==len(e) and all(0<k<16 for k in e))
        kinds[e]+=1
        energy+=len(e)
    check(energy==N and kinds[()]==NC and kinds[(1,8)]==NC)
    check(sum(a for k,a in kinds.items() if len(k)==1)==NV+NO)
    tests=0
    rescued=0
    for e in kinds:
        keep=e in ((),(1,),(8,))
        if keep:
            rescued+=kinds[e]
        for a,b in ((0,0),(0,1),(1,0),(1,1)):
            correct=a+2*b+4*a+8*b
            for x in range(16):
                v=Q*int(x==correct)+int((x^correct) in e)
                for lift in (0,-1,1,2**111+23):
                    # Strip the exact Q multiple first to avoid floating point for large lifts.
                    check(round(F(v+lift*Q**2,Q))%Q==int(x==correct))
                    if keep:
                        # Both outer sites read the controlling symbol. Undo the
                        # unique low flip there if the row belongs to this class.
                        z=x^(e[0] if e else 0)
                        q,rem=divmod(v+lift*Q**2,1 if e else Q)
                        check(rem==0 and q%2==int(z==correct))
                    tests+=1
    old={r["heights"]:r for r in read(PRIOR/"results/hidden_subsets.csv")}
    table_rows=[]
    for count in range(1,9):
        for sites in combinations(HEIGHTS,count):
            active=sum(1<<i for i,y in enumerate(END) if y in sites)
            hit=sum(a for e,a in kinds.items() if len(e)==1 and e[0]&active)
            # Even coarsenings within sites cannot give both distinct one-site
            # changes the same altered tuple. A missed change equals the target tuple.
            if active:
                check(hit==int(old[" ".join(str(i) for i in END if i in sites)]["hit_one"]))
            for x,y in ((a,b) for a in range(2) for b in range(2)):
                correct=(0,0)
                first=(x,0)
                second=(0,y)
                check(first==correct or second==correct or first!=second)
            r=F(1) if -7 in sites and 7 in sites else widths(min(sites),max(sites))[0]/widths(-7,7)[1]
            z,l=burden(C,F(hit,N),r)
            check(l>LIMIT,sites,l)
            table_rows.append(dict(sites=" ".join(map(str,sites)),visible=hit,
                width_floor_femto=(r*10**15).__floor__(),tilt=str(z),
                loss_floor_femto=(l*10**15).__floor__()))
    table(out/"obstruction.csv",table_rows)
    worst=min(table_rows,key=lambda r:r["loss_floor_femto"])
    check(len(table_rows)==255 and worst["sites"]=="-7 -5")
    check(worst["loss_floor_femto"]>=1512774000000000 and rescued==28180)
    check(lg(F(N,rescued))<LIMIT)
    return dict(test="full-width control, fixed visible subset and separate covers",
                masks=len(table_rows),sectors=N,unit_energy=True,decoder_cells=tests,
                minimum_certified_loss_femto=worst["loss_floor_femto"],best_sites=worst["sites"],
                rescued=rescued,local_correction_up=print_up(lg(F(N,rescued))),
                scope="charge of this proof method only",counterexample_to_price=False)
