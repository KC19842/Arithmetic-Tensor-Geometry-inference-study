"""Which frequencies escape the ungraded estimates alone?"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from certify import EPS, lg, print_up, check, table, upper_ratio
from markers import certificate as old, efficiency
from bounds import certificate, dual, charges
from verify_numbers import margin
from barrier import MASSES


def scores(r,kind):
    return tuple(F(r[kind+str(i)]) for i in range(3))


def ablation(out):
    a=old(8,1000)
    row=certificate(8,1000)
    e=scores(row,"e")
    prev=tuple(F(a[j]) for j in ("zero","one","two"))
    g=scores(row,"g")
    simple=(F(1,2),F(1,2),F(0))
    u,v=F(row["u"]),F(row["hub2"])
    c0,c1=charges(8,v,(u,))
    # Full, unconditioned binary marker on n locations plus full choice bit.
    flat=(efficiency(1+c0),efficiency(1+c0),efficiency(1+c1))
    trials=[]
    for name,x in (("v17",prev),("jointly_tuned",e)):
        for method,y in (("two_terms",simple),("full_length_marker",flat),
                         ("subset_marker",g)):
            z=dual(x,y,F(1))
            price=F(z["loss_up"])
            gap=margin(price)
            trials.append(dict(ternary=name,alternative=method,charge=z["loss_up"],
                strict_g64=int(gap>0),gap_units=gap,margin=f"{gap/(1<<92):.12f}"))
    check(trials[0]["charge"]==a["loss_up"] and trials[-1]["charge"]==row["loss_up"])
    check(all(t["strict_g64"]==int(t["alternative"]=="subset_marker") for t in trials))
    table(out/"ablation.csv",trials)


def root_floor(x,num,den):
    # Rational lower enclosure of x^(num/den) on [0,1].
    check(0<=x<=1)
    if x in (0,1):
        return x
    scale=10**18
    target=x.numerator**num*scale**den
    mul=x.denominator**num
    lo,hi=0,scale
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**den*mul<=target:
            lo=mid
        else:
            hi=mid
    check(lo**den*mul<=target<(lo+1)**den*mul)
    return F(lo,scale)


@lru_cache(None)
def fractional(x):
    return root_floor(x,200,189)


def cond(v,p):
    return root_floor(sum(fractional(x)*k for x,k in zip(v,p,strict=True)),189,200)


def frontier(plan,out):
    types=dict(plan.types)
    check({k:n for k,n in types.items() if k[2]&129==129}=={(16,8,129):12})
    for (dx,n,mask),num in types.items():
        check(dx==16 and n==8 and num>0)
        if mask!=129:
            ys=[2*i-7 for i in range(8) if mask>>i&1]
            check(upper_ratio(min(ys),max(ys))<=F(189,200))
    z=certificate(8,1000)
    e=scores(z,"e")+(F(0),)
    g=scores(z,"g")+(F(0),)
    lam=F(z["mix"])
    base=F(z["mass_lower"])
    # A strict upper bound for 2^(-3/2).
    target=F(353553390593273763,10**18)
    check(8*target**2>1)
    small,large=F("0.306030"),F("0.307385")
    def lower(v,c):
        check(v[1]>2*v[2])
        return v[0]*c+v[1]*(1-2*c-EPS)+v[2]*(c+EPS)
    check(lower(g,small)>target and lower(e,large)>target)
    eta=lam*(e[0]-e[1])+(1-lam)*(g[0]-g[1])
    waste=eta*(2-EPS)-base
    check(waste>0)
    max_extra=F("0.0016")
    check(base+max_extra*waste>target)
    penalty=F("0.0034612")
    err=F("0.0673")
    check(base+penalty*err>target)
    rows=[]
    for size in range(1,5):
        for subset in combinations(range(4),size):
            p=tuple(F(int(i in subset),size) for i in range(4))
            def gain(v):
                val=cond(v,p) if size>1 else v[subset[0]]
                return val-sum(t*x for t,x in zip(v,p,strict=True))
            m=lam*gain(e)+(1-lam)*gain(g)
            error=1-max(p)
            check(m>=penalty*error)
            rows.append(dict(classes=" ".join(map(str,subset)),error=str(error),
                 gain_lower=str(m),penalty=str(penalty*error),verified=1))
    table(out/"prediction_vertices.csv",rows)
    conditional=[]
    # V17's mixtures and the new limiting frequencies. These are
    # diagnostics for the earlier estimates before directional weights.
    from obstacles import P
    for name,masses in (("V17",MASSES),("V18",P)):
        for i in sorted(set(range(0,257,16))|set(range(223,257))):
            h=F(i,256)
            values=[]
            for score in (e,g):
                s=F()
                for j,mass in enumerate(masses):
                    p=tuple((1-h)*a+h*int(j==k) for k,a in enumerate(masses))
                    s+=mass*cond(score[:3],p)
                values.append(s)
            conditional.append(dict(frequencies=name,control_weight=str(h),best_up=print_up(lg(1/max(values))),
                 marker_up=print_up(lg(1/values[0])),product_up=print_up(lg(1/values[1]))))
    table(out/"context_examples.csv",conditional)
    return dict(scope="ungraded estimates only",necessary_clean_open=[str(small),str(large)],discard_fraction_below=str(max_extra),
                prediction_error_below=str(err),penalty=str(penalty),energy_price=str(eta),
                unused_energy_below=print_up((target-base)/eta))


def run(plan,out):
    ablation(out)
    return frontier(plan,out)
