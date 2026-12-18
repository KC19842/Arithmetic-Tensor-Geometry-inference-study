"""Exact CPU codecs for the two-site identity. Python integers avoid overflow."""
import hashlib
from itertools import product
from random import Random
from exponents import D,Q,Q_BITS,stagger,save,mass


def decode(scaled,b):
    return ((scaled+(1<<(b-1))) >> b) % Q


def pack(block,bits):
    return sum(x << (bits*i) for i,x in enumerate(block))


def recover(n,k,bits=Q_BITS):
    return tuple(n%Q if not i else decode(n,bits*i) for i in range(k))


def triple(block):
    x,y,z=block
    s=1<<25
    f,g=s*x+y,s*y+z
    h=-s*s*f+s*g
    assert h==s*z-s**3*x
    return tuple(decode(v,25) for v in (f,g,h))


def group_sizes(dim,r):
    z,count=divmod(dim,r)
    for _ in range(count):
        yield z+1
    for _ in range(r-count):
        yield z


def grouped(x,r):
    start=channels=raw=0
    out=[]
    for k in group_sizes(len(x),r):
        digit=x[start:start+k]
        v=pack(digit,Q_BITS)
        w=(k-1)*Q_BITS+4
        assert v.bit_length()<=w
        out.extend(recover(v,k))
        start+=k
        raw+=w
        channels+=1
    assert start==len(x) and channels==r
    return bytes(out),raw


def triples(x,r):
    lost=len(x)-r
    assert 3*lost<=len(x)
    out=[]
    for i in range(0,3*lost,3):
        out.extend(triple(x[i:i+3]))
    out.extend(x[3*lost:])
    return bytes(out)


def literal(seq):
    # Enumerate the actual nonzero entries of the Kronecker product.
    factors=[[(i,i,0) for i in range(D)]+[(0,1,e),(1,0,-e)] for e in seq]
    for item in product(*factors):
        row=col=exp=0
        for i,j,p in item:
            row=row*D+i
            col=col*D+j
            exp+=p
        yield row,col,exp


def checks(out):
    data=[]
    for k in range(1,5):
        total=0
        maxbits=0
        for block in product(range(D),repeat=k):
            v=pack(block,Q_BITS)
            assert recover(v,k)==block
            assert tuple((pack(block,4)>>(4*i)) & 15 for i in range(k))==block
            if k==3:
                assert triple(block)==block
            total+=1
            maxbits=max(maxbits,v.bit_length())
        assert total==D**k and maxbits==Q_BITS*(k-1)+4
        data.append(dict(block=k,inputs=total,raw_bits=maxbits,packed_bits=4*k,
            verified_25_bit_triples=total if k==3 else 0,errors=0))
    save(out/"blocks.csv",data)
    return sum(v["inputs"] for v in data)


def vectors(out):
    rows=[]
    for m in range(1,5):
        d,r=D**m,(D-1)**m
        seed=77400+m
        rng=Random(seed)
        tests=[bytes(d),bytes([15])*d,bytes(i%D for i in range(d)),
               bytes(15*(i%2) for i in range(d))]
        tests.extend(bytes(rng.getrandbits(4) for i in range(d)) for _ in range(8))
        digest=hashlib.sha256(b"".join(tests)).hexdigest()
        for tag,seq in (("equal",(Q_BITS,)*m),("stagger",stagger(m)),("guard",stagger(m,Q_BITS+1))):
            b=sum(seq)
            dest=[[0]*d for _ in tests]
            errors=entries=0
            for i,j,p in literal(seq):
                n=1<<(p+b)
                entries+=1
                errors+=decode(n,b)!=int(i==j)
                for x,y in zip(tests,dest):
                    y[i]+=n*x[j]
            assert entries==(D+2)**m and errors==mass(seq,D)[0]-d
            wrong=sum(sum(decode(v,b)!=u for v,u in zip(y,x)) for x,y in zip(tests,dest))
            assert (wrong>0)==(tag=="equal" and m>1)
            rows.append(dict(m=m,recipe=tag,seed=seed,dimension=d,rank=r,b=b,inputs=len(tests),
                values=d*len(tests),wrong_values=wrong,wrong_basis_cells=errors,
                raw_field_bits="",packed_bits=4*d,inputs_sha=digest))
        for x in tests:
            y,raw=grouped(x,r)
            assert y==x and raw==Q_BITS*(d-r)+4*r
            if m<=2:
                assert triples(x,r)==x
        for tag,b in ([("grouped",26),("triples",25)] if m<=2 else [("grouped",26)]):
            rows.append(dict(m=m,recipe=tag,seed=seed,dimension=d,rank=r,b=b,inputs=len(tests),
                values=d*len(tests),wrong_values=0,wrong_basis_cells=0,
                raw_field_bits=raw if tag=="grouped" else "",packed_bits=4*d,inputs_sha=digest))
    save(out/"vectors.csv",rows)
    return dict(values=sum(r["values"] for r in rows), bad_equal=sum(r["wrong_values"] for r in rows),
                valid_values=sum(r["values"] for r in rows if not r["wrong_values"]))
