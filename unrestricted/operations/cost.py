"""Communication charges, CPU timing reductions and empirical Pareto sets."""
from fractions import Fraction as Fr
from math import comb
from decimal import Decimal as D, localcontext
from statistics import median
from itertools import product
from bench import read,write,SIZES,PLACES,PANELS,METHODS,BLOCKS


def radius(h):
    with localcontext() as ctx:
        ctx.prec=40
        return (D(1)+(D(h)/16)**2).sqrt()


def model(place,panel,mode):
    # Each pair is (bits on the first link, bits on the second).
    # For A there is one source link with both labels.
    a=place=="A"
    forward=(8,0) if a else (4,4)
    reply=(8,0) if a else (4,4)
    # Common operation model for a scalar implementer. Packing two
    # symbols costs one shift and one OR, unpacking one shift and mask.
    # Arithmetic excludes address generation and lookup reads.
    enc,dec,contract=(2,2,1) if a else (4,4,1)
    extra=setup=0
    if mode=="raw":
        forward=(16,0) if a else (8,8)
        reply=(8,0) if a else (8,8)
        enc=dec=0
    elif mode=="linear":
        enc+=4
        dec+=4
    elif mode=="lookup" and a:
        contract=0
        setup=extra=256
    elif mode=="entropy" and panel=="skew":
        r=Fr(47,16)
        forward=(2*r,0) if a else (r,r)
        if not a:
            reply=(r,r)
        # Prefix scalar counts per nibble, with one operation per
        # packed or unpacked bit. m and k are the nonzero and >=2 fractions.
        m,k=Fr(1,2),Fr(7,16)
        count=2 if a else 4
        enc=count*(1+7*m+k+r)
        dec=count*(2+5*m+2*k+r)
    elif mode in ("dense","factor"):
        dense=mode=="dense"
        width=16 if dense else 8
        bits=width*(64 if dense else 32)
        forward=(8+bits,0) if a else (4,bits)
        if not a:
            reply=(4,64)
        enc=0 if a else 2
        dec=(31 if dense else 10)+(0 if a else 2)
        contract=2*width-1+1+3
        extra=16*bits//8+width*8
        setup=0 if dense else 16
    elif mode in ("stream","positional"):
        # Source rank-one selector, pair lookup, one product and
        # extraction. A narrow cast is charged as a mask.
        extra=(64 if mode=="stream" else 16) if a else 8
        setup=16
        if not a:
            reply=(4,8)
        enc=2 if a else 3
        dec=2 if a else 3
        contract=6 if a else 10
    # charge link service and physical distance separately
    bits=sum(forward)+sum(reply)
    d0,d1=(radius(4),D(0)) if a else (radius(3),radius(5))
    first,second=forward[0]+reply[0],forward[1]+reply[1]
    bitdist=D(str(float(first)))*d0+D(str(float(second)))*d1
    return dict(fwd0=float(forward[0]),fwd1=float(forward[1]),
                rev0=float(reply[0]),rev1=float(reply[1]),bits=float(bits),
                bit_distance=f"{bitdist:.9f}",rounds=2,packets=2 if a else 4,
                critical_bits=float(max(forward)+max(reply)),
                encoder=float(enc),decoder=float(dec),contraction=contract,
                ops=float(enc+dec+contract),extra_setup_ops=setup,
                extra_tables=extra)


def interval(v):
    # Exact binomial order-statistic coverage for continuous iid blocks.
    n=len(v)
    assert n==BLOCKS
    a=sorted(v)
    j=max(i for i in range(n//2) if 40*sum(comb(n,k) for k in range(i))<=2**n)
    assert j==10
    return a[j],median(a),a[-1-j]


def stats(raw,peaks):
    data=[]
    for n,place,panel in product(SIZES,PLACES,PANELS):
        block=[r for r in raw if (int(r["n"]),r["place"],r["panel"])==(n,place,panel)]
        def times(key):
            seq=[r for r in block if r["method"]==key]
            assert list(map(lambda r:int(r["block"]),seq))==list(range(BLOCKS))
            return [Fr(int(r["elapsed_ns"]),int(r["iterations"])) for r in seq],[
                    Fr(int(r["setup_50_ns"]),50) for r in seq]
        ref,_=times("packed")
        for mode in METHODS:
            run,setup=times(mode)
            mem,=[int(r["trace_bytes"]) for r in peaks if (int(r["n"]),r["place"],
                  r["panel"],r["method"])==(n,place,panel,mode)]
            charge=model(place,panel,mode)
            ratios=interval([x/y for x,y in zip(run,ref,strict=True)])
            times_ns=interval(run)
            startup=median(setup)
            data.append(dict(n=n,place=place,panel=panel,method=mode,**charge,
                cpu_lo_ns=float(times_ns[0]),cpu_ns=float(times_ns[1]),
                cpu_hi_ns=float(times_ns[2]),setup_ns=float(startup),
                relative_lo=f"{float(ratios[0]):.5f}",relative=f"{float(ratios[1]):.5f}",
                relative_hi=f"{float(ratios[2]):.5f}",peak_bytes=mem,
                charged_bytes=mem+charge["extra_tables"]+32))
    return data


def pareto(rows):
    result=[]
    for n,p,q in product(SIZES,PLACES,PANELS):
        sub=[r for r in rows if (r["n"],r["place"],r["panel"])==(n,p,q)]
        for batches,rate in product((1,100),(0,1,100)):
            values=[]
            for r in sub:
                # rate=0 is the isolated CPU model. Other rates in
                # Gbit/s assume parallel, symmetric links, 100 ns/round
                # of fixed delay and no streaming overlap.
                link=(n*r["critical_bits"]/rate+100*r["rounds"]) if rate else 0
                common=r["setup_ns"]/batches+link
                v=(r["charged_bytes"],r["bits"],float(r["bit_distance"]),
                   r["ops"]+r["extra_setup_ops"]/(n*batches),r["rounds"],r["packets"])
                values.append((r["method"],v,common+r["cpu_lo_ns"],
                               common+r["cpu_ns"],common+r["cpu_hi_ns"]))
            for k,x,lo,mid,hi in values:
                dom=[]
                clear=[]
                for name,y,lower,other,upper in values:
                    if k==name or not all(a<=b for a,b in zip(y,x)):
                        continue
                    if other<=mid and (other<mid or x!=y):
                        dom.append(name)
                    if upper<lo:
                        clear.append(name)
                result.append(dict(n=n,place=p,panel=q,batches=batches,gbit_s=rate,
                     method=k,amortized_ns=f"{mid:.3f}",efficient=int(not dom),
                     dominates_it=" ".join(dom),separated_intervals=" ".join(clear)))
    return result
