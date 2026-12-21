"""Recompute hulls, entropy endpoints and interval charges without the primary formulas."""
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from collections import Counter
from math import comb
from certify import read,check,Q,PRIOR
from zipfile import ZipFile
from io import StringIO
import csv


def hull(points):
    pts=sorted(set(points))
    def chain(seq):
        p=[]
        for c in seq:
            while len(p)>=2:
                a,b=p[-2:]
                cross=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
                if cross>0:
                    break
                p.pop()
            p.append(c)
        return p
    return chain(pts)[:-1]+chain(reversed(pts))[:-1]


def width(points):
    p=hull(points)
    return sum(D((b[0]-a[0])**2+(b[1]-a[1])**2).sqrt()
               for a,b in zip(p,p[1:]+p[:1],strict=True))/32


def dec(x):
    t=F(x)
    return D(t.numerator)/t.denominator


def log(x):
    return x.ln()/D(2).ln()


def H(p):
    return -p*log(p)-(1-p)*log(1-p) if p else D(0)


def bounds(r):
    n=int(r["readers"])
    a=(0,0)
    rem=[(16,y) for y in range(8//n-8,8,16//n)]
    if int(r["extra"]):
        rem.append((12,0))
    d=width([a,*rem])
    ratio=max(width([a]+[p for p in rem if (p[1]<=0)==side])/d for side in (True,False))
    b=width([a,(16,int(r["lo"])),(16,int(r["hi"]))])/d
    c0,x=map(dec,(r["switch"],r["active"]))
    e=1/D(Q**2-1)
    D1=lambda c:-(1-x)*log(c)-x*log(1-2*c-e)-H(x)
    for field,val in [
        ("b_up",b),("r_up",ratio),("below",1-b*log(1-c0-e)),
        ("left",b*D1(c0)+2*ratio*H(x/2)),("right",b*D1(D(".35"))+2*ratio*H(x/2)),
        ("above",-b*log(D(".35")))]:
        check(-D("1e-65")<=D(r[field])-val<D("1.1e-15"),r,field,val)
    check(max(D(r[f]) for f in ("below","left","right","above"))==D(r["loss_up"]))
    return d,ratio,width(rem)/d


def controls(out):
    A=(0,0)
    whole=width([A,(16,7),(16,-7)])
    b=width([A,(16,7),(16,-5)])/whole
    r=width([A,(16,-5),(16,-7)])/whole
    check(r<D(".741") and b<D(".945"))
    def value(x,r,b,t):
        return -b*((1-x)*log(D(21299)/65536)+x*log(D(t)/65536)+H(x))+r*H(x)
    for row in read(out/"subsets.csv"):
        group=[int(u) for u in row["sites"].split()]
        rr=width([A]+[(16,u) for u in group])/whole
        cost=value(dec(row["active"]),rr,b,int(row["hit"]))
        check(-D("1e-65")<=D(row["loss_up"])-cost<D("1.1e-15"))
    s=read(out/"controls.csv")
    for row in s:
        u=D(1) if row["test"] in ("full_activation","both_full") else r
        v=D(1) if row["test"] in ("full_cover","both_full") else b
        val=value(dec(row["active"]),u,v,16058)
        check(-D("1e-65")<=D(row["loss_up"])-val<D("1.1e-15"))
    check(value(D(".2"),r,b,13940)<D("1.5")<value(D(".2"),r,b,13939))
    # Different recurrence for the selector sum. Check every bit ceiling including the large rows.
    for row in read(out/"finite.csv"):
        n,k=int(row["n"]),int(row["k"])
        count=partial=1
        for j in range(k):
            count=count*(n-j)//(j+1)
            partial+=count
        check(count==comb(n,k))
        den=count*21299**(n-k)*16058**k
        num=(16*n+1)<<(16*n)
        for col,p,q in [("cover_bits",num,den),("activation_bits",partial,1),
                        ("interpolation_bits",1+n*((1<<48)-1),1)]:
            bits=int(row[col])
            check((q<<(bits-1))<p<=(q<<bits))
        val=(945*int(row["cover_bits"])+741*(int(row["activation_bits"])+int(row["interpolation_bits"])))
        check(F(row["upper"])==F(val,1000*n))


def additional(out):
    """A different reconstruction using comb, exact ceiling division and a decimal tilt."""
    bits=lambda m:(m-1).bit_length()
    ceiling=lambda p,q:(p+q-1)//q
    masks={}
    for row in read(out/"brief.csv"):
        n,k=int(row["n"]),int(row["k"])
        if n not in masks:
            masks[n]=sum(comb(n,j) for j in range(k+1))
        tag=row["rule"]
        gate=tag=="two_letters"
        contexts=96784 if gate or tag.startswith("uniform") else 16
        x,y=(24341,18352) if gate else (21299,16058)
        valid=comb(n,k)*x**(n-k)*y**k
        required=(contexts*n+1)*65536**n
        count=ceiling(required,valid)
        check((count-1)*valid<required<=count*valid)
        shifts=[bits(count)]
        if gate:
            shifts.insert(0,bits(ceiling((3*n+1)*8**n,7**n)))
        else:
            shifts.append(0)
        check(shifts==[int(row["first_shift_bits"]),int(row["second_shift_bits"])])
        if tag=="uniform_compact":
            inter=bits(1+k*(4*24492-2))
        else:
            inter=0 if tag=="odd_integer" else bits(k*(2**(24492 if tag=="uniform_all_bits_short" else 48)-1)+1)
        check(int(row["evaluation_bits"])==inter and bits(masks[n])==int(row["activation_bits"]))
        weight=741 if tag in ("local_grid","uniform_compact") else 1000
        value=F(741*bits(masks[n])+945*sum(shifts)+weight*inter,1000*n)
        check(value==F(row["upper"]) and int(value<F(3,2))==int(row["passes"]))
    # No shape code from the filter is imported. Recover single-hit counts directly.
    freq={(-7,5):4588,(-5,7):4588,(-7,):3441,(-5,):3441,(5,):3440,(7,):3440}
    allsites=[(16,y) for y in range(-7,8,2)]
    D0=width([(0,0),*allsites])
    observed=set()
    for row in read(out/"obstruction.csv"):
        ys=frozenset(map(int,row["sites"].split()))
        observed.add(ys)
        t=sum(v for k,v in freq.items() if ys.intersection(k))
        check(t==int(row["visible"]))
        rho=width([(0,0)]+[(16,y) for y in ys])/D0
        z=dec(row["tilt"])
        ell=D(row["loss_floor_femto"])/10**15
        check(ell>D("1.512774"))
        check(log(D(65536)/21299)+(1-rho)*log(1-z)>=ell-D("1e-65"))
        if t:
            check(log(D(65536)/t)+(1-rho)*log(z)>=ell-D("1e-65"))
    check(len(observed)==255)


def check_intervals(out,panels):
    with ZipFile(PRIOR/"results/intervals.csv.zip") as archive:
        reference={(r["panel"],r["id"],r["plan"]):r for r in csv.DictReader(
            StringIO(archive.read("intervals.csv").decode("utf8")))}
    changes={(r["panel"],r["id"],r["plan"]):r for r in read(out/"changed_intervals.csv")}
    check(len(changes)==len(read(out/"changed_intervals.csv")))
    grid=read(out/"split.csv")
    markers=read(out/"marker_profiles.csv")
    shapes={(int(r["readers"]),int(r["extra"]),int(r["lo"]),int(r["hi"])):r for r in grid}
    geometries={k:bounds(r) for k,r in shapes.items()}
    check(len(shapes)==len(grid))
    staged=geometries[8,1,-7,7]
    check(staged[2]>D(".615")>D(".573"))
    check(geometries[8,0,-7,7][2]<D(".573"))
    archive,fresh=panels
    cases=[*archive.items(),*((("fresh",g),v) for g,v in fresh.items())]
    checked=affected=0
    spans={}
    packed=Counter()
    for (panel,i),plans in cases:
        for c in plans:
            key=panel,i,c.name
            t=reference.pop(key)
            check(int(t["width_hi"])==c.width and int(t["nominal_lo"])==c.lower)
            remove=changes.pop(key,None)
            if c.common!=((0,0),):
                check(remove is None)
                continue
            n=c.n
            extra=int(any(dx==12 for (dx,_,_),_ in c.types))
            options=[]
            for (dx,m,mask),count in c.types:
                if dx==12:
                    continue
                if (m,mask) not in spans:
                    u=-8+8//m+(16//m)*((mask&-mask).bit_length()-1)
                    v=-8+8//m+(16//m)*(mask.bit_length()-1)
                    spans[m,mask]=width([(0,0),(16,u),(16,v)]),u,v
                options.append(spans[m,mask])
            _,lo,hi=max(options)
            k=n,extra,lo,hi
            # Mirrored supports can tie at the analytic width.
            if k not in shapes:
                k=n,extra,-hi,-lo
            row=shapes[k]
            packed[k]+=1
            cap=width([(0,0),(16,lo),(16,hi)])/geometries[k][0]
            marker=min(F(a["loss_up"]) for a in markers if int(a["readers"])==n
                       and cap<=dec(a["bound_b"]))
            bound=min(F(row["loss_up"]),marker)
            value=max(int(t["v16_lo"]),c.lower-(bound*c.width).__ceil__())
            check((value>int(t["v16_lo"]))==(remove is not None),key)
            if remove:
                check(value==int(remove["lower_v17"]) and F(remove["new_coefficient"])==bound)
            if extra and t["calculation"]=="relay_dichotomy":
                check(bound<F(t["coefficient"]) and c.lower-(bound*c.width).__ceil__()>=int(t["v16_lo"]))
                affected+=1
            checked+=1
    check(not reference and not changes and affected==88)
    check(all(packed[k]==int(r["histograms"]) for k,r in shapes.items()))
    return dict(schedules=len(grid),direct_histograms=checked,extra_site_reproofs=affected,
                extra_remote_ratio_lower_millionths=int(staged[2]*10**6),
                extra_split_ratio_upper_millionths=int(staged[1]*10**6)+1)


def run(out,panels):
    with localcontext() as ctx:
        ctx.prec=78
        controls(out)
        additional(out)
        return check_intervals(out,panels)
