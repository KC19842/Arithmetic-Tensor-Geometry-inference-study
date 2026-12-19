"""Push one corrected label through the frozen learned score using finite integers."""
from math import prod
import numpy as np
from panel import ROOT,save,certify
from cases import sha,score,prepare,definitions
from challenge import construct
from prices13 import Q

LIMIT=2*15**6
assert LIMIT<Q//2 and (Q+1)*LIMIT+Q//2<1<<51


def blocks(x,f,h):
    """Select the cell at (i,k) of field zero and its field-one counterpart.

    All appearances at the same address in a query change together.
    """
    i,j,k,l=x.T
    positive=1
    negative=1
    degrees=[]
    for field,table in enumerate(f):
        a,b,c,d=((w>>(field*h))&((1<<h)-1) for w in (i,j,k,l))
        ac,bd,ad,bc=[table[y,z].astype(np.int64) for y,z in ((a,c),(b,d),(a,d),(b,c))]
        if field<2:
            eq1=a==b
            eq2=c==d
            p=1+(eq1&eq2).astype(np.int64)
            q=eq1.astype(np.int64)+eq2
            degrees.append((ac,p,q))
            positive=positive*np.where(p==2,1,bd)
            negative=negative*np.where(eq2,1,ad)*np.where(eq1,1,bc)
        else:
            positive=positive*ac*bd
            negative=negative*ad*bc
    return 2*positive,negative,degrees


def signed(residue):
    return ((residue+Q//2)&(Q-1))-Q//2


def trial(x,f,h,target):
    P,N,((a,p,q),(b,r,s))=blocks(x,f,h)
    def evaluate(i,j):
        return P*i**p*j**r-N*i**q*j**s
    direct=evaluate(a,b)
    assert direct.dtype==np.int64 and np.all(np.abs(direct)<=LIMIT)
    assert np.array_equal(direct&(Q-1),target)
    aa,bb=a&~1,b&~1
    # Collapse all uncorrected operands once. At most two coefficients
    # are nonzero in the degree-two polynomial in a.
    pos,neg=P*b**r,N*b**s
    c=[np.where(p==k,pos,0)-np.where(q==k,neg,0) for k in (0,1,2)]
    ordinary=c[0]+a*(c[1]+a*c[2])
    assert np.array_equal(ordinary,direct)
    # Algebraic rank-eight code. Evaluate each component over the two alternatives.
    m=aa+Q*(aa+1)
    z=aa*aa+Q*(aa+1)*(aa+1)
    packed=c[0]*(1+Q)+c[1]*m+c[2]*z
    actual=np.where(a&1,(packed+Q//2)>>26,packed)
    assert np.array_equal(signed(actual),direct)
    # Restricted fixed grid equivalent with two integer syntax lanes.
    even=evaluate(aa,b)
    odd=evaluate(aa+1,b)
    assert np.array_equal(packed,even+Q*odd)
    assert np.array_equal(np.where(a&1,odd,even),direct)
    # Negative control. Two equal-radix reciprocal factors, one final
    # decoder. Split the sum into powers of Q to avoid int64 overflow.
    t0,t1,t2,t3=[evaluate(aa+i,bb+j) for i,j in ((0,0),(0,1),(1,0),(1,1))]
    n=(a&1)+(b&1)
    cross=t1+t2
    carry=(cross*Q+t0+Q*Q//2)//(Q*Q)
    product_decoded=signed(np.where(n==0,t0,np.where(n==1,cross,t3+carry)))
    # Joint grouping pairs (a,b) with (a xor 1,b xor 1) using one bit.
    u=np.where((b^a)&1,t1,t0)
    w=np.where((b^a)&1,t2,t3)
    group=u+w*Q
    assert np.array_equal(signed(np.where(a&1,(group+Q//2)>>26,group)),direct)
    samples=np.unique(np.r_[np.arange(min(64,len(a))),np.flatnonzero(product_decoded!=direct)[:8]])
    for t in samples:
        literal=int(t0[t])+int(cross[t])*Q+int(t3[t])*Q*Q
        den=Q**int(n[t])
        assert int(product_decoded[t])%Q==((2*literal+den)//(2*den))%Q
    # The entire learned tables meet the separate carry-free condition.
    if f.max()<=14:
        assert (n!=2).all() or (carry[n==2]==0).all()
    return dict(outputs=len(x),alias_rows=int(((p==2)|(q>0)).sum()),
            degree_two=int((c[2]!=0).sum()),one_errors=0,rank_three_errors=0,
            grouped_errors=0,product_errors=int((product_decoded!=direct).sum()),
            checked_bigint=len(samples),peak_word=int(np.abs(packed).max()),
            input_sha=sha(x),output_sha=sha(target))


def run(out):
    with np.load(ROOT/"scores/results/model.npz",allow_pickle=False) as file:
        model=dict(file)
    rows=[]
    for phase in ("confirm_small","confirm_large"):
        captured={int(r["case"]):r for r in certify.read(ROOT/"planning/results"/phase/"checks.csv")
                  if r["plan"]=="packed"}
        for i,(h,n,kind,seed) in enumerate(definitions(phase)):
            x,f,_,y=prepare(model,h,n,kind,seed)
            header=captured[i]
            assert (sha(x),sha(f),sha(y))==tuple(header[k+"_hash"] for k in ("input","table","output"))
            rows.append(dict(panel=phase,case=i,h=h,kind=kind,seed=seed,**trial(x,f,h,y)))
    previous=ROOT/"price_feasibility"/"results"
    for r,orig in zip(certify.read(previous/"challenge.csv"),certify.read(previous/"queries.csv"),strict=True):
        t=tuple(int(r[k]) for k in ("t1","t3","t5","t7"))
        x,_=construct(t)
        f=model["f9"]
        y=(score(x,f,9)%Q).astype(np.int32)
        assert sha(x)==orig["input_sha"] and sha(y)==orig["output_sha"]
        # Row 1, field-zero (i,k) occurs just once in the first g256 block.
        # This is a single outer label for g64, packed and g256.
        a,b,c,d=(x[:256]&511).T
        assert sum(np.count_nonzero((u==a[1])&(v==c[1]))
                    for u,v in ((a,c),(b,d),(a,d),(b,c)))==1
        rows.append(dict(panel="challenge",case=int(r["case"]),h=9,kind=r["kind"],seed="",
                         **trial(x,f,9,y)))
    save(out/"scores.csv",rows)
    fields=("outputs","alias_rows","degree_two","one_errors","rank_three_errors",
            "grouped_errors","product_errors","checked_bigint")
    total={k:sum(r[k] for r in rows) for k in fields}
    assert total["product_errors"]>0 and total["alias_rows"]>0 and total["degree_two"]>0
    return dict(**total,cases=len(rows),peak_word=max(r["peak_word"] for r in rows))
