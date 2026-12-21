"""Upper/lower log bounds by outward fixed-point squaring, independent of V16's series."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path
import csv
import json

ROOT=Path(__file__).resolve().parent
PRIOR=ROOT.parent/"v16"
ATG="d8a83e95f2784780115951f4e26343f0de305676"
V16="cad2d31693e8957f6e1fdeb917246aa5d9c76bb1"
SCALE=1<<160
Q=1<<26
EPS=F(1,Q*Q-1)
BITS=62
LIMIT=F(3,2)


def check(flag,*message):
    if not flag:
        raise ValueError(message)


def ceil(x):
    return -(-x.numerator//x.denominator)


def dump(path,value):
    path.write_text(json.dumps(value,sort_keys=True,ensure_ascii=False,indent=2,allow_nan=False)+"\n",
                    encoding="utf8",newline="\n")


def table(path,rows,fields=None):
    rows=list(rows)
    check(fields or rows,path)
    with path.open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(path):
    with path.open(newline="",encoding="utf8") as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def logs(x):
    """Certified interval of log2(x) by its first 62 binary digits."""
    x=F(x)
    check(x>0,x)
    n=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**n:
        n-=1
    m=x/F(2)**n
    check(1<=m<2)
    if m==1:
        return F(n),F(n)
    for prec in (160,256,512,1024):
        u=1<<prec
        left,right=int(m*u),ceil(m*u)
        digit=n
        for _ in range(BITS):
            left,right=left**2//u,(right**2+u-1)//u
            digit*=2
            if left>=2*u:
                digit+=1
                left,right=left//2,(right+1)//2
            elif right>=2*u:
                break
        else:
            return F(digit,1<<BITS),F(digit+1,1<<BITS)
    raise ArithmeticError(x)


def lg(x):
    return logs(x)[1]


def h(p):
    check(0<=p<=1)
    return sum((x*lg(1/x) for x in (p,1-p) if x),F())


def div(x,c,t):
    """Upper bound on -(1-x) log c - x log t - h(x), even when c+t<1."""
    check(0<=x<=1 and 0<c<=1 and 0<=t<=1 and c+t<=1)
    return sum((q*lg(q/p) for q,p in ((1-x,c),(x,t)) if q),F())


def print_up(x,digits=15):
    scale=10**digits
    units=ceil(x*scale)
    check(units>=0)
    return f"{units//scale}.{units%scale:0{digits}d}"


def radii(y):
    z=(256+y*y)*SCALE**2
    a=isqrt(z)
    return F(a,SCALE),F(a+int(a*a!=z),SCALE)


def widths(lo,hi):
    """A=(0,0) and all other points (16,y), in units of 1/16."""
    check(lo<=hi)
    return tuple((a+b+hi-lo)/32 for a,b in zip(radii(lo),radii(hi),strict=True))


def upper_ratio(lo,hi,r=7):
    check(-r<=lo<=hi<=r)
    return min(F(1),widths(lo,hi)[1]/widths(-r,r)[0])


def crosscheck():
    """Use exact powers for coarse logarithm inequalities on a dense rational set."""
    checks=0
    for n in range(1,161):
        for d in (1,3,19,23,211):
            x=F(n,d)
            a,b=logs(x)
            lo=(a*128).__floor__()
            hi=ceil(b*128)
            check(F(2)**lo<=x**128<=F(2)**hi and b-a<=F(1,1<<BITS),x)
            checks+=1
    for y in range(-7,8):
        a,b=radii(y)
        check(a*a<=256+y*y<=b*b)
    return checks
