"""Show a counterexample to inferring per-request accuracy from Frobenius error."""
import json
import numpy as np
from model import N_BITS, TOL, sparse, direct, min_width, room

def demo(n=N_BITS):
    d=1<<n
    h=d//2
    r=room(n,TOL)
    ids=np.asarray([[0,d-2,h,d-2],[0,d-2,0,d-2],[0,d-4,h,d-4]],dtype=np.int64)
    truth=direct(ids,n)
    exact=sparse(ids,n)
    approx=sparse(ids,n,r)
    assert np.array_equal(truth,exact)
    assert approx.tolist()==[1,1,0] and truth.tolist()==[0,1,0]
    result=dict(bits=n,alphabet=d,grid_bits=1,modulus=128,
                tolerance=str(TOL),minimum_per_bank=min_width(n,TOL),folds=r,
                global_squared_error=8*r,permitted_squared_error=int((TOL*d)**2),
                rows=[dict(fields=k,expected=x,exact=x,folded=y) for k,x,y in
                      zip(ids.tolist(),truth.tolist(),approx.tolist())])
    return result

if __name__=='__main__':
    print(json.dumps(demo(),indent=2))
