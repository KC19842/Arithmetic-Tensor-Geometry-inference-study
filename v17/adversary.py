"""Independent stress tests of the V17 single-error filters, with explicit failing variants."""
from collections import Counter
from itertools import product
from certify import check,table,Q
from sectors import NC,NP


def local(high,low):
    return 1+2*(low^(high&1))


def valuation(d):
    check(d!=0)
    return (d&-d).bit_length()-1


def pair_test():
    # The selected sites each see every nonzero low offset for every low value.
    shifts=Counter()
    for parity in (0,1):
        for low,offset in product(range(256),range(1,256)):
            y=local(parity,low)
            b=local(parity,low^offset)
            check(1<=min(y,b)<max(y,b)<=511 and (y&b&1))
            shifts[valuation(y-b)]+=1
    check(min(shifts)==1 and max(shifts)==8)
    for i in range(NP):
        difference=i^(i+NC)
        check(difference&1 and ((NC+i)^difference)==i)
        for high in (0,1):
            check(valuation(local(high,0)-local(high^difference,0))==1)
    # For every possible low letter, XOR of a high parity changes the output by two.
    check(all(abs(local(1,u)-local(0,u))==2 for u in range(256)))
    # Wrong tuples outside the projected 48 bits can collide with the correct code.
    # Include such wrong words and unrestricted positive/negative lift sizes.
    tests=0
    for y,b in product(range(1,512,2),repeat=2):
        if y==b:
            continue
        other=2*((y*71+b*29)%256)+1
        right=y*other
        wrong=b*other
        divisor=Q*(1<<valuation(right-wrong))
        check(divisor<=1<<34)
        for z,h,j in ((0,right,-(1<<180)+3),(1,wrong,(1<<311)+11),
                      (2,right,-1),(3,wrong,7),(4,1,10**71+9)):
            value=Q*int(z==0)+int(z==1)+Q**2*j
            out,rem=divmod((h-wrong)*value,divisor)
            check(rem==0 and out%2==int(z==0))
            tests+=1
    return dict(paired_high_shifts=NP,low_ordered_transitions=sum(shifts.values()),
                valuation_counts={str(i):v for i,v in sorted(shifts.items())},lift_cells=tests)


def coefficients():
    # Two distinct active positions and one clean one. Each U projection has an
    # invisible bit. Small numbers permit enumeration with unrelated lift entries.
    col=range(8)
    exp=lambda x:x>>1
    examples=[(0,2),(6,1),(2,5),(3,7),(4,0)]
    checked=0
    for (a,u),(b,v),c in product(examples,examples,(0,7)):
        target=(a,b,c)
        degree=min(exp(a),exp(u))+min(exp(b),exp(v))
        for x,y,z in product(col,repeat=3):
            # Four subset choices with signs, including exponents that coincide.
            coeff=(int(exp(x)+exp(y)==degree)-int(exp(u)+exp(y)==degree)
                   -int(exp(x)+exp(v)==degree)+int(exp(u)+exp(v)==degree))
            raw=1
            for j,(i,t,w) in enumerate(zip((x,y,z),target,(u,v,None),strict=True)):
                lift=(-1)**(j+i)*(1+(i+1)*(1<<(71+43*j)))
                raw*=Q*int(i==t)+int(i==w)+Q*Q*lift
            extract,rem=divmod(coeff*raw,Q**3)
            check(rem==0 and extract%2==int((x,y,z)==target))
            checked+=1
    return checked


def defect_test():
    """All off-target positions critical modulo 2^(t+1) may share one bad projection."""
    tests=0
    for t in (0,1,7,26,42,51):
        for y in range(8):
            for z in range(4):
                if z==y//2:
                    continue
                for x in range(8):
                    for j in (-(1<<265)+1,1,10**90+77):
                        if x==y:
                            raw=(1<<t)*3
                        elif x//2==z:
                            raw=7-x*3
                        else:
                            raw=(1<<(t+1))*(11+x)
                        raw+=Q**2*j
                        power=min(y//2,z)
                        val,rem=divmod(raw*(int(x//2==power)-int(z==power)),1<<t)
                        check(rem==0 and val%2==int(x==y))
                        tests+=1
    return tests


def compact():
    """F2 coefficient vectors packed into integers. Test 2, 3 and 4 groups."""
    def times(a,b):
        r=0
        while b:
            if b&1:
                r^=a
            a<<=1
            b>>=1
        return r
    tests=distinct=0
    for parts in ((4,4),(2,3,3),(2,2,2,2)):
        d=sum(parts)
        words=[]
        for bits in range(1<<d):
            v=1
            start=0
            for w in parts:
                local_bits=bits&(((1<<w)-1)<<start)
                v=times(v,1|(local_bits<<d))
                start+=w
            check(v.bit_length()-1<=len(parts)*(2*d-1))
            check((v>>d)&((1<<d)-1)==bits)
            words.append(v)
        check(len(set(words))==1<<d)
        distinct+=len(words)
        for x,y in product(words,repeat=2):
            if x==y:
                continue
            p=x^y
            q=times(p,times(p,p))
            check(q and valuation(q)==3*valuation(p))
            tests+=1
    return dict(encoded_words=distinct,ordered_distinctions=tests)


def negatives(out):
    rows=[]
    def fail(name,ok,example):
        check(ok,name)
        rows.append(dict(removed_condition=name,obstruction=example))
    # One binary visible coordinate plus one hidden bit.
    fail("visibility",0//2==1//2,"Correct and bad words 00 and 01 have the same projected code.")
    # Only one bad root is supplied, so another bad cell can survive the polynomial.
    fail("one_bad_root",divmod(1,Q)[1]!=0,
         "With one active root at code 1 a second unit error at code 0 survives division by Q.")
    fail("valuation_headroom",Q*Q+(Q*Q)*(-1)==0,
         "A pre-lift diagonal of Q squared can be cancelled by lift -1.")
    def encode(x):
        return local(0,x[0])*local(0,x[1])
    fail("odd_multiplier_single_change",encode((0,1))==encode((1,0)),
         "Swapping two unequal factors leaves their product unchanged.")
    fail("first_hit",(1+1)%2==0,"Two covering preimages added unconditionally can cancel modulo two.")
    # Per-term integrality is false even when the polynomial is exactly zero.
    fail("premature_division",1%Q!=0 and (1-1)%Q==0,
         "The two contributions 1/Q and -1/Q must be summed before integrality is checked.")
    table(out/"negative_controls.csv",rows)
    return len(rows)


def run(out):
    return dict(integer_filter=pair_test(),dense_three_copy_cells=coefficients(),compact=compact(),
                multiple_defect_cells=defect_test(),negative_controls=negatives(out))
