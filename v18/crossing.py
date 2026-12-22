"""Price bound with directional markers, clean pivots and a remote parity test."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from certify import check, EPS, SCALE, lg, logs, print_up, widths, table, upper_ratio
from markers import efficiency
from bounds import certificate, charges, wire, automatic, dual
from limits import scores, cond

Y=F(7,16)
W=widths(-7,7)
RHO=2*Y/W[0]
B=F(189,200)
MU=F(334,100000)
LABELS=("clean","single","single_cross","double","double_cross","discard")
ORD=(0,1,1,2,2,3)
CROSS=(0,0,1,0,F(1,2),0)
Z3=F(132,125)
Z2=F(551,500)


def skew(hub,p,z):
    _,r=wire(8,hub)
    d=(1-hub)**2+Y**2
    r_low=F(isqrt(int(d*SCALE**2)),SCALE)/W[1]
    check(0<r_low<r and z>1 and 0<p<1)
    normalizer=(1+p*(z-1))*(1+p*(1/z-1))
    check(normalizer>1)
    return r*lg(normalizer),r_low*logs(z)[0],r*lg(z)


def family(v):
    x,y,h,u,w=(F(v[k]) for k in ("x","z","hub3","u","hub2"))
    c=charges(8,h,(x,y))
    k,lo,hi=skew(h,x/2,Z3)
    b0=1-(x+y)/2
    # The normalizer cancels in differences. Verify the two gaps
    # using lower distance bounds, independently of the upper costs.
    for s,t,i,j in ((1-x-y,x,b0,x/2),(x,y,x/2,y/2)):
        check(min(s/t,i/j)>1 and (h*logs(s/t)[0]+Y*logs(i/j)[0])/W[1]>hi)
    e=tuple(efficiency(v0+k) for v0 in c)
    ex=efficiency(c[1]+k-lo)
    b0=charges(8,w,(u,))[0]
    k2,lo2,hi2=skew(w,u/2,Z2)
    a,r=wire(8,w)
    step=a*lg((1-u)/u)+r*lg((2-u)/u)
    check((w*logs((1-u)/u)[0]+Y*logs((2-u)/u)[0])/W[1]>hi2)
    f,g=automatic(b0+k2,step,F(1))
    _,gx=automatic(b0+k2,step-lo2,F(1))
    return (e[0],e[1],ex,e[2],e[2],F(0)),(f,f,f,g,gx,F(0))


def mix(e,g):
    row=dual(e,g,F(1))
    l=F(row["mix"])
    m=tuple(l*i+(1-l)*j for i,j in zip(e,g,strict=True))+(F(0),)
    eta=m[0]-m[1]
    M=F(row["mass_lower"])
    check(eta>0 and m[0]>=eta and all(m[i]>=M+eta*(1+EPS-i) for i in range(4)))
    return l,m,eta,M


def conditional(e,g,l,m):
    # Extremes of the two regions for min(p_clean,p_single+p_double).
    weights=[tuple(F(int(i==j)) for i in range(6)) for j in range(6)]
    for j in range(1,5):
        weights.append(tuple(F(int(i in (0,j)),2) for i in range(6)))
    results=[]
    for p in weights:
        def point(v):
            if max(p)==1:
                return v[p.index(1)]
            return cond(v,p)
        score=l*point(e)+(1-l)*point(g)
        mix_mass=sum(k*m[i] for k,i in zip(p,ORD,strict=True))
        crossing=sum(k*w for k,w in zip(p,CROSS,strict=True))
        overlap=min(p[0],sum(p[1:5]))
        slack=score-mix_mass-MU*(crossing+overlap)
        check(slack>=0,p,slack)
        results.append(dict(support=" ".join(k for k,x in zip(LABELS,p,strict=True) if x),
            crossing_mass=str(crossing),overlap=str(overlap),efficiency_lower=str(score),
            base=str(mix_mass),slack_lower=str(slack)))
    return results


@lru_cache(None)
def proof():
    v=certificate(8,1000)
    E,G=scores(v,"e"),scores(v,"g")
    l0,_,eta,M=mix(E,G)
    e,g=family(v)
    l,m,tilted_eta,H=mix(tuple(e[k] for k in (0,1,3)),tuple(g[k] for k in (0,1,3)))
    tests=conditional(e,g,l,m)
    # The four independent bounds use variables c, Z, U and B' in CROSSING.md.
    # R >= a - d*c, R >= M + eta*(U+B'/2), R >= H + MU*Z,
    # K*R >= 1/2 - EPS/4 + c/4 - (Z+U+B')/2.
    # Positive weights eliminate c, Z and B'. The remaining U coefficient
    # is positive. It is safe to omit it.
    d=G[0]-G[2]
    a=G[0]-EPS*d
    check(d>0 and G[0]==G[1] and G[0]>=2*G[2] and EPS<1)
    K=1/efficiency(RHO)
    weight_c,weight_z,weight_b=1/(4*d),1/(2*MU),1/eta
    total=K+weight_c+weight_z+weight_b
    lower=(F(1,2)-EPS/4+a*weight_c+H*weight_z+M*weight_b)/total
    check(8*lower**2>1)
    rate=print_up(lg(1/lower))
    check(F(rate)<F("1.49982"))
    record=dict(label_cap=str(B),z3=str(Z3),z2=str(Z2),mu=str(MU),
          mix_original=str(l0),mix_skew=str(l),slope_original=str(eta),
          slope_skew=str(tilted_eta),mass_original=str(M),mass_skew=str(H),
          detector_up=str(RHO),parity_factor_up=str(K),coefficient_c=str(weight_c),
          coefficient_z=str(weight_z),coefficient_b=str(weight_b),
          mass_lower=str(lower),loss_up=rate)
    values=[dict(row=k,energy=i,cross_weight=str(w),ternary=str(x),subset=str(y))
            for k,i,w,x,y in zip(LABELS,ORD,CROSS,e,g,strict=True)]
    return record,values,tests


@lru_cache(None)
def applies(types):
    # Verify the actual label sets for every application, including the
    # separate (12,0)/16 site. That site never enters the agreement test.
    full=0
    seen=set()
    for (x,n,mask),count in types:
        check(count>0)
        if x==12:
            check((n,mask)==(1,1) and F(3,4)<B*W[0])
            continue
        check(x==16 and n==8 and 0<mask<256)
        sites=[2*i-7 for i in range(n) if mask>>i&1]
        seen.update(sites)
        if mask&129==129:
            full+=count
        else:
            check(upper_ratio(min(sites),max(sites),7)<=B)
    check(seen==set(range(-7,8,2)))
    return full


def run(plan,out):
    result,efficiencies,tests=proof()
    check(applies(plan.types)==12)
    masks=[]
    for mask in range(1,256):
        ys=[2*i-7 for i in range(8) if mask>>i&1]
        width=upper_ratio(min(ys),max(ys),7)
        shared=mask&129==129
        check((width==1) if shared else (width<=B))
        masks.append(dict(mask=mask,left=min(ys),right=max(ys),both=int(shared),width_up=print_up(width)))
    table(out/"grid_masks.csv",masks)
    table(out/"directional.csv",efficiencies)
    table(out/"conditional_vertices.csv",tests)
    table(out/"dual.csv",[result])
    return result
