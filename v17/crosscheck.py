"""Independent checks of the two-error extensions and the limit of the one-error schedule."""
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from math import comb
from certify import check,read


def seed_table():
    """Construct the offset order as lists. Index selection uses no V16 function."""
    seeds=1<<32
    single=list(range(1,256))
    double=[(x,y) for x in single for y in single if x!=y]
    def hits(booleans):
        k,r=divmod(seeds,len(booleans))
        return k*sum(booleans)+sum(booleans[:r])
    by={}
    for m in (2,4,8,16,32,64,128,256):
        by[m]=hits([v%m!=0 for v in single]),hits([a%m!=0 and (a-b)%m==0 for a,b in double])
    return by


def run(out,parity):
    from independent import width,log,H,dec
    seed=seed_table()
    N=1<<32
    def dimensions(z):
        return int(z).bit_length()-int(z&(z-1)==0)
    def verify_shift(a,b,h):
        check(b*(1<<(h-1))<a<=b*(1<<h))
    with localcontext() as ctx:
        ctx.prec=80
        d0=width([(0,0),(16,-7),(16,7)])
        remote=width([(16,-7),(16,-5),(16,5),(16,7)])/d0
        sw=width([(0,0),(16,-1)])/d0
        b=width([(0,0),(16,-7),(16,5)])/d0
        r=width([(0,0),(16,-7),(16,-5)])/d0
        check(remote<D(".573") and sw<D(".656"))
        frequencies=[((-7,5),4588),((-5,7),4588),((-7,),3441),((-5,),3441),((5,),3440),((7,),3440)]
        orig=read(out/"original_rule.csv")
        check(len(orig)==255)
        c=D(21299)/65536
        for row in orig:
            choices=set(map(int,row["sites"].split()))
            hit=sum(u for sites,u in frequencies if choices.intersection(sites))
            check(hit==int(row["hit"]))
            t=D(hit)/65536
            a=width([(0,0)]+[(16,j) for j in choices])/d0
            # Exact limiting optimum for the separately priced original type argument.
            if t<=c and (t==0 or a>=b):
                exact=-b*log(c)
            elif t>=c:
                exact=min(a,b)-b*log(t+c)
            else:
                v=b/(b-a)
                # This branch is only used for visibly narrower activation hulls.
                exact=-(b-a)*log(c**v+t**v)
            check(exact>=D(row["loss_floor_femto"])/10**15-D("1e-65"),row)
            check(exact>D("1.46127985586698"))
        def Dtype(nums,amounts,starts,probs):
            q=[D(i)/sum(nums) for i in nums]
            type_charge=sum(u*log(65536*u/h) for u,h in zip(q,amounts,strict=True) if u)
            seed_charge=sum(u*log(D(N)/v) for u,v in zip(q[starts:],probs,strict=True) if u)
            return b*type_charge+sw*seed_charge
        for row in read(out/"residue_schedules.csv"):
            m=int(row["colors"])
            n=[int(row[key]) for key in ("clean","paired","single","double")]
            check(tuple(int(row[key]) for key in ("single_seeds","double_seeds"))==seed[m])
            val=Dtype(n,[21299,9176,6882,10650],2,seed[m])+r*H(1-D(n[0])/sum(n))
            check(0<=D(row["loss_up"])-val<D("1.1e-15"))
        for name in ("all_positions_limit","subset_limit"):
            row=parity[name]
            n=[row[key] for key in ("clean","single","double")]
            rate=remote
            if name=="subset_limit":
                rate*=H(1-D(n[0])/sum(n))
            val=Dtype(n,[21299,13762,21299],1,seed[2])+rate
            check(0<=D(row["loss_up"])-val<D("1.1e-15"),name,val)
        checked=0
        for tag in ("two_error","parity_cover"):
            for row in read(out/(tag+".csv")):
                n=int(row["n"])
                c=int(row["clean"])
                k=n-c
                total=1
                term=1
                for j in range(k):
                    term=term*(n-j)//(j+1)
                    total+=term
                thin=row.get("mode")=="subset"
                if tag=="two_error":
                    p,i,g=map(int,(row["paired"],row["low_single"],row["low_double"]))
                    high=int(row["high_shift_bits"])
                    a=int(row["selector_bits"])
                    check(a==dimensions(total))
                    costs=741*a
                    count=term*comb(k,g)*comb(k-g,i)*21299**c*9176**p*6882**i*10650**g
                    h1,h2=seed[4]
                else:
                    i,g=map(int,(row["single"],row["double"]))
                    high=int(row["high_bits"])
                    a=int(row["parity_bits"])
                    check(a==(min(n,1+dimensions(total)) if thin else n))
                    costs=573*a
                    count=term*comb(k,g)*21299**(c+g)*13762**i
                    h1,h2=seed[2]
                check(i+g==k or tag=="two_error" and i+g+int(row["paired"])==k)
                verify_shift((16*n+1)*(2 if thin else 1)*65536**n,count,high)
                weight=h1**i*h2**g
                for base,key,val in [(34,"seed_bits" if tag=="parity_cover" else "seed_shift_bits","loss_up"),
                    (96784,"full_union_seed_bits" if tag=="parity_cover" else "all_contexts_seed_bits",
                     "full_union_up" if tag=="parity_cover" else "full_context_up")]:
                    j=int(row[key])
                    verify_shift((base*n+1)*N**(i+g),weight,j)
                    check(0<=F(row[val])-F(costs+high*945+656*j,1000*n)<F(1,10**15))
                checked+=1
        return dict(original_rule_subsets=len(orig),finite_rows=checked,residue_schemes=len(seed),
                    parity_limits=2)
