"""Finite-power certificates. No enumeration of the full input box is required."""
from math import comb, isqrt
from fractions import Fraction as F
from itertools import combinations,product
from certify import check, table, widths, lg, print_up
from bounds import certificate, PROPOSALS, charges
from verify_numbers import margin, root
from geometry16 import S

ELL=20
SIZE=1<<ELL
MOD=SIZE+9
BUDGET=F("1.500950823505726")


def bits(k):
    return (k-1).bit_length()


def remainder(x,p):
    while x.bit_length()>=p.bit_length():
        x ^= p << (x.bit_length()-p.bit_length())
    return x


def lifted(x):
    p=x**3+1
    t=1
    for j in range(1,ELL+1):
        t*=x-64*j
    return p+t


def field(out):
    # Exhaust every monic binary factor of degree at most 10.
    check(all(remainder(MOD,f) for f in range(2,1<<11)))
    check(MOD==(1<<20)+(1<<3)+1)
    signs=[]
    for j in range(1,ELL+1):
        a,b=64*j-1,64*j+1
        ca,cb=lifted(a),lifted(b)
        check(ca*cb<0)
        signs.append(dict(left=a,right=b,value_left=ca,value_right=cb))
    table(out/"roots.csv",signs)
    return dict(modulus="X^20+X^3+1",trial_divisors=(1<<11)-2,real_root_intervals=len(signs))


def mul4(a,b):
    # K=F_2[X]/(X^2+X+1) for an exhaustive model of the evaluation step.
    return remainder((a if b&1 else 0)^((a<<1) if b&2 else 0),7)


def small_field():
    check(all(mul4(i,j)!=0 for i in (1,2,3) for j in (1,2,3)))
    triples=tests=0
    for w in combinations(tuple(product((0,1),repeat=2)),3):
        # For each possible ordering of the three distinct G values
        # the determinant is uniform in the local additive symbols.
        for a,b,c in product((1,2,3),repeat=3):
            if len({a,b,c})<3:
                continue
            counts=[0]*4
            for h in product(range(4),repeat=4):
                u,v,z=[h[i]^h[2+j] for i,j in w]
                det=mul4(mul4(a,b^c),u)^mul4(mul4(b,c^a),v)^mul4(mul4(c,a^b),z)
                counts[det]+=1
                tests+=1
            check(counts==[64]*4)
            triples+=1
    # Real interpolation in the corresponding two-dimensional quotient.
    # X^2-3X+1 has two real roots and reduces to X^2+X+1 mod 2.
    for i,j in product(range(4),repeat=2):
        a,b=i%2,i//2
        c,d=j%2,j//2
        x,y=a*c-b*d,a*d+b*c+3*b*d
        check(x%2+2*(y%2)==mul4(i,j))
    return dict(field_orderings=triples,local_choices=tests,small_products=16)


def bit_product(word):
    # The site words here have two bits each, ordered by site.
    return [2*i+j for i,x in enumerate(word) for j in range(2) if x>>j&1]


def pmul(a,b):
    x=0
    while b:
        if b&1:
            x^=a
        a<<=1
        b>>=1
    return x


def compact_examples():
    words=list(product(range(4),repeat=2))
    L=4
    k=3*(L-1)+1
    features={}
    for w in words:
        a,b=[sum(1<<j for j in bit_product(w) if j//2==i) for i in range(2)]
        x=a^b
        g=pmul(1^(a<<k),1^(b<<k))
        f=pmul(x,x)
        features[w]=x,g,pmul(g,f)
    pairs=triples=0
    for a,b in combinations(words,2):
        check(features[a][1]!=features[b][1])
        pairs+=1
    for a,b,c in combinations(words,3):
        i,p,x=features[a]
        j,q,y=features[b]
        l,r,z=features[c]
        det=pmul(p^r,y^z)^pmul(q^r,x^z)
        vand=pmul(pmul(i^j,i^l),j^l)
        check(det and det% (1<<(2*k))==vand<<k)
        triples+=1
    return dict(words=len(words),pairs=pairs,triples=triples)


def constants():
    x,z,o,u,v=[F(i,10**7) for i in PROPOSALS[8,1000]]
    check(F(certificate(8,1000)["loss_up"])==BUDGET)
    for hub,weights in ((o,(x,z)),(v,(u,))):
        yy=F(7,16)
        lo,hi=widths(-7,7)
        dl,dh=root((1-hub)**2+yy**2)
        check(hub<2*dl and hub+2*dh<2*lo and hub+2*dl>F(19,16)*hi)
        q=charges(8,hub,weights)
        # Enclose the increment directly, without subtracting two upper bounds.
        inc=(hub*lg((1-sum(weights))/weights[-1])+dh*lg((2-sum(weights))/weights[-1]))/lo
        check(inc<F(64,25) and q[-1]>q[0])
    check(F(1415,1000)**2>2)
    # The natural logarithm of 2 is below .694 by summing the same positive
    # series with ratio 1/9 and bounding the remaining tail.
    check(sum(F(2,(2*i+1)*3**(2*i+1)) for i in range(7))+
          F(2,15*3**15)*F(9,8)<F(694,1000))


def cost_row(method,n,overhead):
    coeff=BUDGET+F(overhead,n)
    gap=margin(coeff)
    return dict(method=method,copies=n,overhead_bits=overhead,coefficient_up=print_up(coeff),
                strict_g64=int(gap>0),gap_units=gap,margin=f"{gap/S:.12f}")


def elementary(n,alphabet,L,sites):
    # One indeterminate. Two independent upper bounds for the number of
    # summands used in the selected proof. Take the more expensive one.
    type_count=comb(n+2,2)
    cover=n*alphabet+2
    tri=(n+1)**4*(3*n*(L-1)+1)
    degree=2*sites*(4*L-3)+2*(L-1)
    nested=(n+1)**3*(n*degree+1)
    k=type_count*cover*max(tri,nested)
    return cost_row("integer_polynomials",n,bits(k))


def compact(n,alphabet):
    # Tilt by the exact charge, retain a sublevel set, use the probability of
    # marker types and the sum rule. Fractional powers are checked by integers.
    count=comb(n+2,2)
    r=isqrt(int(F(3,4)*n*F(64,25)**2))+1
    check(4*r**2>=3*n*F(64,25)**2)
    choices=4*r+17
    loss=F(3,2)*choices*F(415,1000)/F(255,256)
    survive=1-F(4*n,SIZE-1)
    cover=n*alphabet*F(694,1000)+2
    check(survive>0)
    k=(loss*cover*ELL/survive)**16 * count**13
    b=(bits(-(-k.numerator//k.denominator))+15)//16
    check(2**(16*(b-1))<k<=2**(16*b))
    return cost_row("field_and_type_weights",n,b)


def run(plan,out):
    constants()
    checked=field(out)
    checked.update(small_field())
    checked.update(compact_examples())
    alphabet=plan.bits
    L=sum(4*n*mask.bit_count() for (dx,m,mask),n in plan.types)
    check((alphabet,L,plan.n)==(96784,97976,8))
    rows=[]
    for n in (4096,8192,12288,16384,20000,24576,32768,40000,65536,100000):
        rows.extend((elementary(n,alphabet,L,plan.n),compact(n,alphabet)))
    table(out/"finite.csv",rows)
    a=elementary(40000,alphabet,L,plan.n)
    b=compact(16384,alphabet)
    check(a["overhead_bits"]==157 and b["overhead_bits"]==66)
    check(a["strict_g64"]==b["strict_g64"]==1)
    return dict(assignment_bits=alphabet,ambient_bits=L,elementary=a,compact=b,checks=checked)
