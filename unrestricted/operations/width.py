"""Exhaustive small-domain arithmetic. Everything in this file is deterministic."""
from fractions import Fraction as R
from itertools import product
from math import ceil
import numpy as np
from protocol import Q, finish, direct_tables

FRACTION=26
YMAX=225
GPAIR_MAX=15*(Q+1)
PROD_MAX=YMAX*(Q+1)
BMAX=Q*GPAIR_MAX
SMAX=Q*PROD_MAX


def round_div(n,d):
    return (2*n+d)//(2*d)


def basis():
    # Table orientation is source row b, consumer column j.
    mat=direct_tables("dense")
    factor=direct_tables("factor")
    counts=[0,0,0,0]
    for a,b,i,j in product(range(16),repeat=4):
        y=int(a==i and b==j)
        literal=Q**(j-b+1) if a==i and j//2==b//2 else 0
        represented=int(mat[b,j])*(a==i)
        assert literal==represented==int(factor[b,j//2])*(a==i)*(Q if j%2 else 1)
        assert round_div(represented,Q)%Q==y
        counts[(0,1,Q,Q*Q).index(literal)]+=1
    assert R(counts[1],Q*Q*256)==R(1,2*Q*Q)
    return dict(entries=sum(counts),zeros=counts[0],small=counts[1],
                target_ones=counts[2],multiples=counts[3])


def limb_test(h0,h1,w,bits):
    """Represent U=(h0<<w)+(h1<<(w+26)) in base 2^bits.

    Digit products have at most eight bits and disjoint support. All scalar
    writes and shifts use the selected finite-width unsigned NumPy dtype.
    The padded 128-bit case uses two 64-bit limbs.
    """
    limb=min(bits,64)
    dtype=np.dtype("uint"+str(limb))
    size=2 if bits==128 else ceil(60/limb)
    packet=np.zeros((size,len(h0)),dtype)
    def put(vals,offset):
        z=vals.astype(dtype)
        j,s=divmod(offset,limb)
        assert j<size
        packet[j] |= z << s
        if s+8>limb:
            packet[j+1] |= z >> (limb-s)
    put(h0,w)
    put(h1,w+26)
    # In the valid domain no half-step is reached. Extracting the
    # eight output bits implements round then mod Q here.
    j,s=divmod(26,limb)
    result=packet[j] >> s
    if s+8>limb:
        result |= packet[j+1] << (limb-s)
    result=result.astype(np.uint8)
    sizes=[int(packet[i].max()) for i in range(len(packet))]
    check=np.zeros(len(h0),np.uint64)
    for i,row in enumerate(packet):
        if i*limb>=64:
            assert not np.any(row)
        else:
            check |= row.astype(np.uint64) << (i*limb)
    return result,check,sizes


def exhaustive():
    # (F[a],G[2k],G[2k+1]) describes all possible local contractions,
    # including values missing from any single fixed table.
    f,lo,hi=np.indices((16,16,16),dtype=np.uint8).reshape(3,-1)
    p0,p1=f*lo,f*hi
    rows=[]
    for bits in (16,32,64,128):
        fail=0
        maximum=0
        samples=0
        limb_max=[]
        for p in (0,1):
            w=26*(1-p)
            target=(p0,p1)[p]
            ref=((p0.astype(np.uint64)+(p1.astype(np.uint64)<<26))<<w)
            assert np.array_equal(finish(ref),target)
            y,check,sizes=limb_test(p0,p1,w,bits)
            assert np.array_equal(ref,check) and np.array_equal(y,target)
            maximum=max(maximum,int(check.max()))
            limb_max.append(sizes)
            # Plain single-container modular wrap, explicitly defined even
            # when Q cannot fit as a divisor in that container. Use a wide
            # final decoder to favor the narrow representation.
            mask=(1<<bits)-1
            for x,z in zip(ref,target):
                fail+=round_div(int(x)&mask,Q)%Q!=int(z)
                samples+=1
        assert maximum==SMAX and maximum+(Q//2)<1<<60
        assert (fail==0)==(bits>=60)
        rows.append(dict(bits=bits,cases=samples,direct_wrap_errors=fail,
                         direct_unsigned_fits=int(bits>=60),
                         direct_signed_fits=int(bits>=61),
                         native_limb_bits=min(bits,64),limbs=len(limb_max[0]),
                         limb_errors=0,maximum=maximum,
                         even_max=" ".join(map(str,limb_max[0])),
                         odd_max=" ".join(map(str,limb_max[1]))))
    return rows


def channels():
    # Compare independently materialized widths with positional range.
    quantities=(("coefficient_scaled",Q*Q),("factor_weight",Q),
                ("consumer_pair",GPAIR_MAX),("scaled_partial",BMAX),
                ("scaled_product",SMAX),("scaled_plus_round",SMAX+Q//2),
                ("stream_product",PROD_MAX),("stream_plus_round",PROD_MAX+Q//2),
                ("positional_pair",15*257),("positional_product",225*257),
                ("separated_digit",225))
    return [dict(quantity=k,maximum=v,unsigned=v.bit_length(),signed=v.bit_length()+1)
            for k,v in quantities]


def registers():
    # Exact unsigned scalar field slots for a *chosen* serial schedule.
    # Fields are register aligned. Do not interpret as compiler allocation.
    # Working set lists independent live fields at the source and the
    # receiver. Multiply-accumulate updates can reuse the accumulator.
    rows=[]
    for bits in (16,32,64,128):
        for mode,channels,width,fields in (
            ("one_hot",16,1,[1,4,4,4,8]),
            ("dense",16,53,[53,4,56,4,60]),
            ("factor",8,27,[27,30,56,4,60]),
            ("stream",1,4,[4,1,30,4,34]),
            ("positional",1,4,[4,1,12,4,16]),
            ("packed",1,4,[4,4,4,4,8])):
            rows.append(dict(mode=mode,slot_bits=bits,b_fields=channels,
                field_bits=width,forward_slots=channels*ceil(width/bits),
                work_fields=" ".join(map(str,fields)),
                work_slots=sum(ceil(n/bits) for n in fields)))
    return rows


def radix_checks():
    # For a postproduct low-digit reduction and a high-digit extraction.
    # Necessity follows from f=g0=15 and g1=0. A tight radix for this
    # product task does not alter the modulus in the ATG experiment.
    rows=[]
    for base in (225,226,256,450,451,512,Q):
        for nearest in (0,1):
            errors=0
            for x,y,z in product(range(16),repeat=3):
                n=x*(y+base*z)
                high=round_div(n,base) if nearest else n//base
                errors+=int((n%base,high)!=(x*y,x*z))
            assert (errors==0)==(base>(2 if nearest else 1)*YMAX)
            rows.append(dict(base=base,extraction="nearest" if nearest else "floor",
                             cases=16**3,errors=errors,
                             unsigned_product_bits=(YMAX*(base+1)).bit_length()))
    return rows


def negatives():
    # Unbounded downstream amplification. Use b odd, F[a]=Q/2 and
    # (G_even,G_odd)=(1,0). Halves round up.
    z=round_div(Q//2,Q)%Q
    assert z==1 and round_div(Q//2-1,Q)==0
    # Two paired labels, first even and second odd. Choose
    # F=(0,1), G=(1,0). The Q and 1/Q off-diagonal terms cancel.
    bad=(0+Q*1)*(R(1,Q)+0)
    assert bad==1
    # Exhaust all parity/value cases for a product of two pair transforms.
    rows=[]
    for a,b in product((0,1),repeat=2):
        failures=0
        for x0,x1,y0,y1 in product(range(16),repeat=4):
            x=x0+Q*x1
            y=y0+Q*y1
            val=round_div(x*y,Q**(a+b))%Q
            failures+=val!=(x0,x1)[a]*(y0,y1)[b]
        assert (failures>0)==(a!=b)
        rows.append(dict(first_parity=a,second_parity=b,cases=16**4,errors=failures))
    return rows
