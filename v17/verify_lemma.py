"""Standalone finite XOR calculation. Python 3.10+. No project imports or input files."""
from fractions import Fraction
from math import comb, isqrt


def require(ok):
    if not ok:
        raise ArithmeticError("certificate failed")


def finite(n,k):
    # Disjoint blocks in the V16 definition. The partial rotation hits both selected legs.
    N=1<<16
    clean=21299
    paired=9176
    single=N-2*clean
    rounds,tail=divmod(single-paired,4)
    visible=paired+2*rounds+min(2,tail)
    require((single,visible,tail)==(22938,16058,2) and paired%4==0)
    # Lower and upper bounds on both exact square roots with denominator 10^6.
    scale=10**6
    p,q=[isqrt(i*scale**2) for i in (305,281)]
    require(1000*(p+q+2+2*scale)<741*(2*p+14*scale))
    require(1000*(p+q+2+12*scale)<945*(2*p+14*scale))

    # Number of possible subsets, exact retained volume and number of independent shifts.
    L=sum(comb(n,j) for j in range(k+1))
    vol=comb(n,k)*clean**(n-k)*visible**k
    numerator=(16*n+1)*N**n
    m=1+(numerator-1)//vol
    require((m-1)*vol<numerator<=m*vol)
    D=k*((1<<48)-1)+1
    def bits(a):
        j=a.bit_length()
        return j-1 if a==1<<(j-1) else j
    l,t,d=bits(L),bits(m),bits(D)
    for x,h in ((L,l),(m,t),(D,d)):
        require(1<<(h-1)<x<=1<<h)
    no_grid=Fraction(741*l+945*t,1000*n)
    with_grid=no_grid+Fraction(d,n)
    return l,t,d,with_grid,no_grid


def verify_parity_bound():
    """Independent certificate using only integers. No import from the V16 row generator."""
    n=5000
    size=2**32
    alts=[(u,v) for u in range(1,256) for v in range(1,256) if u!=v]
    def exact(event):
        whole,extra=divmod(size,len(event))
        return whole*sum(event)+sum(event[:extra])
    q1=exact([u&1 for u in range(1,256)])
    q2=exact([(u&v)&1 for u,v in alts])
    require((q1,q2)==(2155905153,1077952632))
    t=10**8
    full=2*isqrt(305*t*t)+14*t
    require(28000*t<573*full and 2000*(isqrt(257*t*t)+1)<656*full)
    def certificate(c,i,d,thin):
        require(n==c+i+d)
        k=i+d
        # the number of possible positions times the choices of actual sectors
        sector=comb(n,i)*comb(n-i,d)*13762**i*21299**(c+d)
        seed=q1**i*q2**d
        def shift_bits(volume,ambient,factor):
            m=(factor*ambient+volume-1)//volume
            return (m-1).bit_length()
        bits=n
        if thin:
            ball=sum(comb(n,j) for j in range(k+1))
            bits=(ball-1).bit_length()+1
            require(2*(ball-1)<2**bits)
        h=shift_bits(sector,65536**n,(16*n+1)*(2 if thin else 1))
        g=shift_bits(seed,size**k,34*n+1)
        return bits,h,g,Fraction(573*bits+945*h+656*g,1000*n)
    all_bits=certificate(2803,1123,1074,False)
    subset=certificate(3248,895,857,True)
    require(all_bits==(5000,1701,3276,Fraction(6621501,5000000)))
    require(subset==(4668,2278,2617,Fraction(3272113,2500000)))
    print("Remote parity, all positions",all_bits)
    print("Remote parity, selected tests",subset)


def main():
    # Integer factor differences. High XOR offsets are odd. All low replacements are possible.
    require(all((i^(i+21299))&1 for i in range(9176)))
    for parity in (0,1):
        odd={1+2*(v^parity) for v in range(256)}
        require(len(odd)==256)
        require(all((a-b)%512 for a in odd for b in odd if a!=b))
    a=finite(5000,1000)
    b=finite(400,80)
    require(a==(3604,4928,58,Fraction(1846381,1250000),Fraction(1831881,1250000)))
    require(b[:2]==(285,410) and b[-1]==Fraction(119727,80000))
    print("5000 copies, activation / cover / evaluation ceilings",a[:3])
    print("Polynomial filter",a[-2])
    print("Integer filter",a[-1])
    print("Integer filter at 400 copies",b[-1])
    require(all(2*v<3 for v in (a[-2],a[-1],b[-1])))
    verify_parity_bound()
    print("All five coefficients are strictly below 3/2.")


if __name__=="__main__":
    main()
