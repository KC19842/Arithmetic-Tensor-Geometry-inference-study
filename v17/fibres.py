"""V17 brief, context-dependent one-letter cover and a two-letter rescue."""
from fractions import Fraction as F
from itertools import product
from math import comb
from certify import check,table,print_up,LIMIT
from sectors import NC,N,B,R

NV=16058
NO=6880
NB=21299
A_CAP=F(741,1000)
B_CAP=F(945,1000)
M_BITS=96784


def ceilings(u,v=1):
    """Smallest i>=0 with v*2^i >= u, via integer doubling thresholds."""
    check(u>=v>0)
    guess=u.bit_length()-v.bit_length()
    bits=guess+int((v<<guess)<u)
    check((v<<bits)>=u and (not bits or (v<<(bits-1))<u))
    return bits


def number(n,k,c,v,bits):
    valid=comb(n,k)*c**(n-k)*v**k
    top=(bits*n+1)<<(16*n)
    # Compare m to powers of two without computing any logarithm.
    return ceilings(top,valid)


def selector(n,k):
    # Backward recurrence from the central retained term to the empty subset.
    term=tot=comb(n,k)
    for i in range(k,0,-1):
        term,rem=divmod(term*i,n-i+1)
        check(rem==0)
        tot+=term
    check(term==1)
    return ceilings(tot)


def counts(x):
    """Split the exact global masses over the seven live values of X."""
    if x==7:
        return 0,0,0
    def share(n):
        base,extra=divmod(n*8,7)
        return base+int(x<extra)
    return share(NC),share(NV),share(NO)


def gate(x,y):
    c,v,o=counts(x)
    return "C" if y<c else "V" if y<c+v else "O" if y<c+v+o else "D"


def constructions(out):
    """Mass and coverage on mask 65 (three bits), mask 130 (sixteen bits)."""
    from collections import Counter
    total=Counter()
    rows=[]
    for x in range(8):
        by=Counter(gate(x,y) for y in range(N))
        total.update(by)
        c,v,o=counts(x)
        check((by["C"],by["V"],by["O"])==(c,v,o))
        rows.append(dict(x=x,clean=c,visible=v,other=o,double=by["D"]))
    check(total==Counter(C=8*NC,V=8*NV,O=8*NO,D=8*NB))
    check(total["V"]+total["O"]+2*total["D"]==N*8)
    empty_x=sum(all(gate(x,y)=="D" for x in range(8)) for y in range(N))
    check(empty_x==N-max(sum(counts(x)) for x in range(8)))
    check(all(gate(7,y)=="D" for y in range(N)))
    table(out/"gated_rows.csv",rows)
    # The one-variable obstruction fixes the 16-bit control symbol to any double class.
    # In the varying-context example XOR with a context-dependent offset is a permutation.
    for shift in (0,1,7,65535):
        check(len({y^shift for y in range(N)})==N)
    check(NC+NV+NO+NB==N and NC==NB)
    return dict(global_clean=NC,global_visible=NV,global_other=NO,global_double=NB,
        gated_slices=8,fully_discarded_Y_values=empty_x,empty_X_value=7,
        live_clean_min=min(r["clean"] for r in rows[:7]),live_visible_min=min(r["visible"] for r in rows[:7]))


def finite(plan,out):
    check(plan.bits==M_BITS)
    # The first two readers together see 24,492 bits including repeated occurrences.
    full=sum(4*cnt*((mask&3).bit_count()) for (dx,m,mask),cnt in plan.types)
    check(full==24492)
    check(R<A_CAP and B<B_CAP)
    examples=constructions(out)
    entries=[]
    def add(tag,n,k,activation,first,second,interp,location):
        check(location in ("full","local","none") and (location!="none" or interp==0))
        cost=(A_CAP*activation+B_CAP*(first+second)+(A_CAP if location=="local" else 1)*interp)/n
        entries.append(dict(rule=tag,n=n,k=k,activation_bits=activation,first_shift_bits=first,
                            second_shift_bits=second,evaluation_bits=interp,eval_sites=location,
                            upper=str(cost),loss_up=print_up(cost),passes=int(cost<LIMIT)))
        return cost

    n,k=5000,1000
    act=selector(n,k)
    shift=number(n,k,NC,NV,16)
    grid=ceilings(1+k*((1<<48)-1))
    check((act,shift,grid)==(3604,4928,58))
    brief=add("brief",n,k,act,shift,0,grid,"full")
    check(brief==F(1846381,1250000))
    add("local_grid",n,k,act,shift,0,grid,"local")
    direct=add("odd_integer",n,k,act,shift,0,0,"none")
    tiny=add("odd_integer",400,80,selector(400,80),number(400,80,NC,NV,16),0,0,"none")
    check(tiny==F(14965875,10**7))
    all_contexts=number(n,k,NC,NV,M_BITS)
    uniform=add("uniform_48",n,k,act,all_contexts,0,grid,"full")
    check(all_contexts==4941 and uniform==F(14795618,10**7))
    # Trying to read every bit at U in only 5,000 copies would be an invalid extrapolation.
    add("uniform_all_bits_short",n,k,act,all_contexts,0,ceilings(1+k*((1<<full)-1)),"full")
    # Alternative code. Each one-bit term has degree in [full,2*full-1].
    # Higher products cannot cancel those coefficients, even modulo two.
    small=ceilings(1+k*2*(2*full-1))
    compact=add("uniform_compact",n,k,act,all_contexts,0,small,"local")
    check(small==27 and compact==F(14719632,10**7))
    # Cover X^n first, then cover Y^n simultaneously for all live X words and contexts.
    outer=ceilings((3*n+1)<<(3*n),7**n)
    inner=number(n,k,examples["live_clean_min"],examples["live_visible_min"],M_BITS)
    two=add("two_letters",n,k,act,outer,inner,grid,"full")
    check((outer,inner)==(978,3978) and two==F(14823968,10**7))
    table(out/"brief.csv",entries)
    # Elementary entropy sandwich for arbitrary errors changing some word at U.
    n=10**6
    k=n//5
    extra_cover=ceilings(2*(M_BITS*n+1)*(n+1))
    extra_eval=full+ceilings(k+1)
    total=F(7311,5000)+(B_CAP*extra_cover+extra_eval)/n
    check((extra_cover,extra_eval)==(58,24510) and total<LIMIT)
    return dict(brief_bound=str(brief),brief_finite=print_up(brief),interpolation_free=print_up(direct),
                short_interpolation_free=print_up(tiny),uniform_48=print_up(uniform),
                uniform_compact=print_up(compact),compact_grid_bits=small,
                uniform_full=print_up(total),full_bits=full,full_n=n,extra_cover=extra_cover,
                extra_eval=extra_eval,two_letter_bound=print_up(two),examples=examples)


def toy_cover():
    """Actually build two independent lists for a smaller nonuniform example."""
    # Three live values of X, four symbols of Y. At least one C and one V in each live row.
    def tag(x,y):
        if x==3 or y==3:
            return "D"
        return ("C","V","D")[(x+y)%3]
    alphabet=tuple(product(range(4),repeat=2))
    xor=lambda x,s:tuple(a^b for a,b in zip(x,s,strict=True))
    live=[x for x in alphabet if 3 not in x]
    def good(x,y):
        return sorted(tag(i,j) for i,j in zip(x,y,strict=True))==["C","V"]
    def list_cover(points,test):
        remain=set(points)
        chosen=[]
        while remain:
            s=max(alphabet,key=lambda t:sum(test(p,t) for p in remain))
            hit={p for p in remain if test(p,s)}
            check(hit)
            chosen.append(s)
            remain-=hit
        return chosen
    left=list_cover(alphabet,lambda x,s:xor(x,s) in live)
    right=list_cover(product(live,alphabet),lambda xy,s:good(xy[0],xor(xy[1],s)))
    n=overlap=0
    for x,y in product(alphabet,repeat=2):
        hits=[(s,t) for s,t in product(left,right) if good(xor(x,s),xor(y,t))]
        check(hits)
        overlap+=int(len(hits)>1)
        s,t=hits[0]
        # At A choose exactly one pair. Both copies of each symbol apply only their own shift.
        u,v=xor(x,s),xor(y,t)
        check((xor(u,s),xor(v,t),xor(u,s),xor(v,t))==(x,y,x,y))
        n+=1
    check(n==256 and overlap>0 and all(not good((3,3),y) for y in alphabet))
    return dict(first_list=len(left),second_list=len(right),assignments=n,overlap=overlap)
