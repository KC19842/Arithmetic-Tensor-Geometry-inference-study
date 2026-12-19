"""Secondary timing panel allowing one-time table replication."""
from random import Random
from time import perf_counter_ns
from fractions import Fraction as Fr
import gc
import numpy as np
from protocol import inputs, PLACES, PANELS, F, G, nibbles, unpair, halves, words, build, pairs
from bench import write,read,WARM,BLOCKS,SIZES,INPUT_SEED,ORDER_SEED,checksum
from cost import interval,radius

METHODS=("packed","local","table","reciprocal")


def prepare(place,panel,mode):
    if mode=="packed":
        return build(mode,place,panel)
    # Source learns the receiver tables once. Replication setup includes
    # packing, copying and unpacking all 32 entries on the CPU.
    f=unpair(nibbles(F).copy())
    g=unpair(nibbles(G).copy())
    if mode=="table":
        lut=(f[:,None]*g[None,:]).reshape(-1)
    if mode=="reciprocal":
        packed=pairs(g,26,np.uint64)

    def apply(a,b):
        if place=="A":
            z=words(a,b)
            i,j=halves(z.copy())
        else:
            i=unpair(nibbles(a).copy())
            j=unpair(nibbles(b).copy())
        if mode=="table":
            # Retain the sender's selector in A. B's destinations see
            # separate streams, so the sender forms the joint index.
            y=lut[z if place=="A" else words(a,b)]
        elif mode=="reciprocal":
            y=((f[a]*packed[b>>1])>>((b&1)*26)).astype(np.uint8)
        else:
            y=f[a]*g[b]
        return i,j,y
    return apply


def design():
    rng=Random(ORDER_SEED+1)
    for n in SIZES:
        for panel in PANELS:
            for place in PLACES:
                for block in range(BLOCKS):
                    seq=list(METHODS)
                    rng.shuffle(seq)
                    for mode in seq:
                        yield n,panel,place,block,mode


def measure(out):
    last=None
    rows=[]
    previous=gc.isenabled()
    gc.disable()
    try:
        for n,panel,place,block,mode in design():
            key=(n,panel,place)
            if key!=last:
                a,b=inputs(panel,n,INPUT_SEED)
                methods={k:prepare(place,panel,k) for k in METHODS}
                for op in methods.values():
                    for _ in range(WARM):
                        op(a,b)
                    assert checksum(*op(a,b))==checksum(a,b,F[a]*G[b])
                last=key
            t=perf_counter_ns()
            for _ in range(50):
                prepare(place,panel,mode)
            setup=perf_counter_ns()-t
            op=methods[mode]
            reps=4 if n==SIZES[0] else 2
            t=perf_counter_ns()
            for _ in range(reps):
                op(a,b)
            elapsed=perf_counter_ns()-t
            rows.append(dict(n=n,panel=panel,place=place,block=block,method=mode,
                setup_50_ns=setup,iterations=reps,elapsed_ns=elapsed))
    finally:
        if previous:
            gc.enable()
    write(out/"stationary_times.csv",rows)


def verify(source,out):
    by_method={}
    for row,design_row in zip(read(source/"stationary_times.csv"),design(),strict=True):
        n,p,t,k,m=design_row
        assert (int(row["n"]),row["panel"],row["place"],int(row["block"]),row["method"])==design_row
        steps=int(row["iterations"])
        assert steps==(4 if n==SIZES[0] else 2)
        clk=Fr(int(row["elapsed_ns"]),steps)
        start=Fr(int(row["setup_50_ns"]),50)
        assert min(clk,start)>0
        by_method.setdefault((n,p,t,m),[]).append((clk,start))
    rows=[]
    for (n,p,t,m),vals in sorted(by_method.items()):
        a,b=inputs(p,n,INPUT_SEED)
        assert checksum(*prepare(t,p,m)(a,b))==checksum(a,b,F[a]*G[b])
        baseline=by_method[n,p,t,"packed"]
        lo,med,hi=interval([x/u for (x,y),(u,v) in zip(vals,baseline,strict=True)])
        clk=interval([x for x,y in vals])[1]
        start=interval([y for x,y in vals])[1]
        replicated=m!="packed"
        table_bits=128 if replicated else 0
        steady=8 if replicated else 16
        legs=radius(4) if t=="A" else (radius(3)+radius(5))/2
        fields=dict(n=n,panel=p,place=t,method=m,table_bits=table_bits,bits=steady,
               bit_distance=f"{legs*steady:.9f}",rounds=1 if replicated else 2,
               setup_rounds=int(replicated),cpu_ns=float(clk),setup_ns=float(start),
               relative_lo=f"{float(lo):.5f}",relative=f"{float(med):.5f}",
               relative_hi=f"{float(hi):.5f}")
        for u in (1,100):
            fields[f"bits_{u}"]=float(Fr(table_bits,n*u)+steady)
            fields[f"ns_{u}"]=float(clk+start/u)
        rows.append(fields)
    write(out/"stationary.csv",rows)
