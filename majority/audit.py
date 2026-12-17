"""CPU checks of both banks, scaling, fixed-bank ranks and earlier screening rules."""
from pathlib import Path
import csv,json
from fractions import Fraction
import numpy as np
from factors import (basis,dims,plan,build,block,pieces,entry,ordinary,subsets,
                     cover,reduce_block,count,LIMIT)
from cases import probes,scores,target,pairs,METHODS
from bounds import Proposal,conventional,feng
from certificates import witness

HERE=Path(__file__).resolve().parent

def write(path,items):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(items[0]))
        w.writeheader()
        w.writerows(items)

def smallchecks():
    # Verify direct-sum structure by transforming each small full matrix, then
    # compare both banks against an independent polynomial recurrence.
    for b in (0,1):
        U=basis(b)
        assert abs(round(np.linalg.det(U)))==1
        V=np.rint(np.linalg.inv(U)).astype(int)
        assert np.array_equal(V@U,np.eye(4))
        assert np.array_equal(V@V.T,np.array([[1,-1,0,0],[-1,2,0,0],[0,0,1,0],[0,0,0,1]]))
    # Independent minimality check by complete enumeration of small module images.
    for q in (1,2,3):
        for a,p in [(2,1),(3,1)]:
            M=block(a,p)
            vecs=np.indices((1<<q,)*len(M)).reshape(len(M),-1)
            image=np.unique((M@vecs%(1<<q)).T,axis=0)
            killed=int(np.all((2*image)%(1<<q)==0,axis=1).sum())
            assert killed==1<<len(reduce_block(M,q)[2])
    checked=[]
    for n in (3,5,7):
        d,t=dims(n)
        if n<7:
            fields=np.indices((d,)*4,dtype=np.int32).reshape(4,-1).T
        else:
            fields=probes(n,19771,'broad')
        ref=scores(fields,n)
        assert np.array_equal(ref[0]+ref[1],target(fields))
        for q in (1,3,7):
            widths,_=plan(n,q)
            for method in METHODS:
                total=np.zeros(len(fields),dtype=np.int32)
                for b in (0,1):
                    L,R=build(n,q,method,b)
                    assert L.shape==R.shape==(d*d,widths[method])
                    if n<7:
                        # One matrix multiply per bank, then recover the original order.
                        dot=np.rint(L.astype(np.float32)@R.astype(np.float32).T).astype(np.int32)
                        assert L.shape[1]*int(abs(L).max())*int(abs(R).max())<2**24
                        values=dot[pairs(fields,d,b)]
                    else:
                        x,y=pairs(fields,d,b)
                        values=np.empty(len(fields),dtype=np.int32)
                        for start in range(0,len(x),512):
                            sl=slice(start,start+512)
                            values[sl]=np.einsum('ij,ij->i',L[x[sl]],R[y[sl]],dtype=np.int32)
                    if method=='ordinary':assert np.array_equal(values,ref[b])
                    if method in ('reduced','cover'):assert np.all((values-ref[b])%(1<<q)==0)
                    total+=values
                    del L,R
                assert np.array_equal(total%(1<<q),target(fields))
                checked.append(dict(n=n,q=q,method=method,cases=len(fields),
                                    exact_raw=int(np.sum(total==target(fields))),
                                    decoded_correct=int(np.sum(total%(1<<q)==target(fields)))))
    return checked

def audit(folder):
    if not __debug__:raise ValueError('Enable assertions')
    folder.mkdir(parents=True,exist_ok=True)
    totals=[];blocks=[]
    for n in range(3,22,2):
        for q in range(1,8):
            row,parts=plan(n,q)
            # Only a genuine modular factorization is fed to each screen.
            p=Proposal(n,row['reduced'],row['reduced'],0,q,Fraction(0))
            assert not (conventional(p) or feng(p) or witness(p))
            row.update(rank_reject=0,rectangle_reject=0,support_reject=0)
            blocks.extend(parts)
            totals.append(row)
    write(folder/'widths.csv',totals)
    write(folder/'blocks.csv',blocks)
    wide=[]
    for n in (3,5,7,9,11,13,15,17,19,21):
        a=probes(n,73291,'broad')
        ref=scores(a,n)
        fast=np.array([entry(row,n) for row in a])
        assert np.array_equal(fast,np.array(ref).T)
        assert np.array_equal(fast.sum(1),target(a))
        wide.append(dict(n=n,cases=len(a),positive=int(target(a).sum()),
                         cancellations=int(((fast[:,0]!=0)&(fast.sum(1)==0)).sum())))
    write(folder/'analytic.csv',wide)
    checked=smallchecks()
    write(folder/'factor_tests.csv',checked)
    print('Factor tests passed',len(checked),'width settings',len(totals),'blocks',len(blocks))

if __name__=='__main__':
    audit(HERE/'results')
