"""Sufficient variance bounds for a general residual. No such bound is assumed in replay."""
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from certify import EPS,Q,check,lg,table,print_up,upper_ratio
from barrier import C,MASSES,ALPHABET,dec
from markers import certificate

CAP=F(189,200)
GRADES=("zero","one","two")
REVIEW=F(301,200)
HALF=F(3,2)
SCALE=10**16


def guarded_power(x):
    """Lower bound x^(189/200) by exact integer powers without a logarithm."""
    check(0<=x<=1)
    if x in (0,1):
        return x
    target=x.numerator**189*SCALE**200
    m=x.denominator**189
    lo,hi=0,SCALE
    while lo+1<hi:
        j=(lo+hi)//2
        if j**200*m<=target:
            lo=j
        else:
            hi=j
    check(lo**200*m<=target<(lo+1)**200*m)
    return F(lo,SCALE)


def variance_rule(target,floor,ceiling,marker_var,ordinary_var):
    full=certificate(8,1000)
    scores=certificate(8,945)
    # Outside the interior interval, one of the original lines suffices.
    left=1+lg(1/(1-floor-EPS))
    right=lg(1/(F(full["intercept"])+F(full["slope"])*ceiling))
    check(max(left,right)<target)
    data=[]
    for key,v,mu,over in [
        ("markers",marker_var,F(scores["intercept"])+F(scores["slope"])*floor,0),
        ("two_terms",ordinary_var,1-ceiling-EPS,1)]:
        if v is None:
            continue
        cap=mu+v/mu
        # Jensen in the law tilted by the score itself. Prove with integer inequalities.
        check(mu>0 and 0<cap<=1 and 200*target==int(200*target))
        check(mu**200*2**int(200*(target-over))>cap**11)
        bound=over+lg(1/mu)+(1-CAP)*lg(cap)
        check(bound<target)
        data.append(dict(goal=str(target),score=key,clean_min=str(floor),clean_max=str(ceiling),
            variance_max=str(v),mean_min=str(mu),left_up=print_up(left),middle_up=print_up(bound),
            right_up=print_up(right),uniform_up=print_up(max(left,bound,right))))
    return data


def examples(plan,out):
    types=dict(plan.types)
    check(types[16,8,129]==12 and types[16,8,8]>=13)
    check(types[16,8,65] and types[16,8,130])
    high=[(dx,n,k) for dx,n,k in types if k&129==129]
    check(high==[(16,8,129)])
    ratios=[upper_ratio(min(s),max(s)) for _,n,k in types if k&129!=129
            for s in [[2*j-7 for j in range(8) if (1<<j)&k]]]
    check(max(ratios)<CAP)
    coeff=certificate(8,945)
    m=tuple(F(coeff[key]) for key in GRADES)
    g=(F(1),F(1),F(0))
    rows=[]
    def mean(values):
        return sum(a*b for a,b in zip(MASSES,values,strict=True))
    # The control is read at both extremes. A private word selects between the
    # control itself and the XOR with an independent uniform low-width word.
    with localcontext() as ctx:
        ctx.prec=64
        for j in range(17):
            w=F(j,16)
            entry=dict(control_only=str(w))
            for kind,v,ov in (("markers",m,0),("two_terms",g,1)):
                z=tuple((1-w)*mean(v)+w*t for t in v)
                check(mean(z)==mean(v))
                variance=mean([(q-mean(v))**2 for q in z])
                mass=mean([guarded_power(t) for t in z])
                bound=ov+lg(1/mass)
                entry[kind+"_variance"]=str(variance)
                entry[kind+"_up"]=print_up(bound)
                exact=ov-sum(dec(p)*dec(x)**dec(CAP) for p,x in zip(MASSES,z,strict=True)).ln()/D(2).ln()
                check(0<=D(entry[kind+"_up"])-exact<D("1.6e-15"))
            entry["best_conditional"]=min(entry[kind+"_up"] for kind in ("markers","two_terms"))
            rows.append(entry)
    table(out/"context_examples.csv",rows)
    check(F(rows[14]["two_terms_up"])<HALF<F(rows[15]["two_terms_up"])<REVIEW)
    check(F(rows[16]["two_terms_up"])>REVIEW)
    # Class distribution is constant for all control mixtures. A direct local correction
    # works on the original full-control pattern even though these formulas fail there.
    check(sum(MASSES)==1 and MASSES[1]+2*MASSES[2]==1 and C==ALPHABET*MASSES[0])
    tests=0
    for u in range(16):
        for v in range(16):
            for x in range(16):
                for i in range(3):
                    y=u^(1 if i==1 else 0)
                    T=Q*int(x==u)+int(i>=1 and x==(u^1))+int(i==2 and x==(u^2))
                    T+=Q*Q*((-1)**(v+x))*(1+(v+1)*2**110)
                    check(round(F(T,Q))%Q==(x==u))
                    if i<2:
                        result=T if i==1 else T//Q
                        check(result%2==int(x==y))
                    tests+=1
    return len(rows),tests


def run(plan,out,sensitivity):
    check(REVIEW<F(sensitivity["threshold_strict_with_ceiling"]))
    rules=variance_rule(REVIEW,F(295339,10**6),F(30450,10**5),F(16,1000),F(64,1000))
    rules+=variance_rule(HALF,F(29289,10**5),F(31185,10**5),F(39,10000),None)
    table(out/"context_rules.csv",rules)
    n,tests=examples(plan,out)
    return dict(variance_rules=rules,profiles=n,decoder_tests=tests,applied_to_unrestricted_panel=False)
