"""Small analytical controls and fixed-event sensitivity to logical coordinates."""
from pathlib import Path
import argparse
from math import hypot, log2, sqrt
from tempfile import TemporaryDirectory
from policy import NAMES, SAMPLE, np, proposals, estimate, width
from cases import ROOT, read, definitions, prepare, save_csv
from confirm import PHASES
from prices import modular_lower
from report import mean_ratio
import json


def mathematical_controls(out):
    # Triangle with base 1 and distance 1, an interior extra point, two labels.
    key=np.array([0,0,0,1,1])
    y=np.array([-.5,.5,.2,0.,0.])
    active=np.ones(5,dtype=bool)
    u,labels=width(key,y,active,1.)
    assert abs(u-(hypot(1,.5)+.5+1))<1e-12 and labels==2
    assert abs(width(key,y,np.arange(5)!=2,1.)[0]-u)<1e-12
    assert width(key,np.zeros(5),active,1.)==(2.,2)
    assert abs(width(key,-y,active,1.)[0]-u)<1e-12
    assert abs(width(key,2*y,active,2.)[0]-2*u)<1e-12
    # Star distortion. A centered equilateral triangle attains 2/sqrt(3).
    z=np.array([[2/sqrt(3),0.],[-1/sqrt(3),1.],[-1/sqrt(3),-1.]])
    np.testing.assert_allclose(np.linalg.norm(z-np.roll(z,1,axis=0),axis=1),2.)
    np.testing.assert_allclose(np.linalg.norm(z,axis=1),2/sqrt(3))
    # Two unit-distance sites, Y=I_16, w=4, delta=1, chi=0.
    # G[0,0]=2^q and (for mixed cases) L[1,1]=2^-b. Use integer scaled tensors.
    rows=[]
    for q in (1,2,4,8,26):
        for b in (0,1,2,4):
            for mixed in (False,True):
                scale=1<<b
                y=np.eye(16,dtype=np.int64)*scale
                g=np.zeros_like(y)
                g[0,0]=scale<<q
                l=np.zeros_like(y)
                l[1,1]=int(mixed)
                z=y-l-g
                eps=int(mixed)/(4*scale)
                assert np.array_equal(y,z+l+g)
                assert not np.any(g%(scale<<q))
                assert np.linalg.norm(l)/np.linalg.norm(y)==eps
                lower=modular_lower(4.,1.,eps,b,q,0.)
                rank=int(np.count_nonzero(z.diagonal()))
                true_price=log2(rank)
                assert lower is None or lower<=true_price+1e-12
                if b==0 and not mixed:
                    assert lower==4.
                rows.append(dict(q=q,b=b,numeric_error=int(mixed),epsilon=eps,
                           theta=round(1-log2(1+3*eps)-b/(b+q),9),
                           lower="" if lower is None else round(lower,9),exact_price=round(true_price,9)))
    assert modular_lower(4,1,1.,1,1) is None
    assert len({r["lower"] for r in rows if r["numeric_error"]==1 and r["b"]==2})>1
    save_csv(out/"toy.csv",rows)


def experiment(src,out):
    out.mkdir(exist_ok=True,parents=True)
    mathematical_controls(out)
    results=[]
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    variants={"standard":(1.,None),"line":(0.,None),"double":(2.,None),"shuffle":(1.,5678)}
    for phase in PHASES:
        path=src/phase
        hw=json.loads((path/"hardware.json").read_text(encoding="utf8"))
        resources={(int(r["h"]),r["plan"]):r for r in read(path/"resources.csv")}
        observed={(int(r["case"]),r["plan"]):r for r in read(path/"times.csv")}
        choices={(int(r["case"]),r["rule"]):r for r in read(path/"selection.csv")}
        for k,job in enumerate(definitions(phase)):
            h,n,_,s=job
            x=prepare(model,*job)[0]
            train={p:float(observed[k,p]["trial5_us"]) for p in NAMES}
            test={p:float(observed[k,p]["gpu_us"]) for p in NAMES}
            for variant,(spread,perm) in variants.items():
                features=[estimate(x[:SAMPLE],h,p,dict(resources[h,p],batch=n),hw,spread,perm)
                          for p in NAMES]
                rankings=proposals(features,s)
                if variant=="line":
                    assert all(r["geometry"]==r["cut"] for r in features)
                    assert rankings["combined"]==rankings["replacement"]
                assert rankings["arithmetic"]==rankings["geometry"]
                for rule in ("geometry","combined"):
                    proposal=rankings[rule][:3]
                    choice=min(proposal,key=train.get)
                    ref=choices[k,rule]
                    initial=ref["ranking"].split()[:3]
                    if variant=="standard":
                        assert initial==proposal and ref["selected"]==choice
                    results.append(dict(panel=phase,case=k,variant=variant,rule=rule,
                        changed_first=int(initial[0]!=proposal[0]),
                        changed_set=int(set(initial)!=set(proposal)),changed_decision=int(ref["selected"]!=choice),
                        chosen=choice,ratio=round(test[choice]/min(test.values()),8)))
    save_csv(out/"embedding.csv",results)
    summary=[]
    for variant in variants:
        for rule in ("geometry","combined"):
            group=[r for r in results if r["variant"]==variant and r["rule"]==rule]
            summary.append(dict(variant=variant,rule=rule,cases=len(group),
                  changed_first=sum(r["changed_first"] for r in group),
                  changed_set=sum(r["changed_set"] for r in group),
                  changed_decision=sum(r["changed_decision"] for r in group),
                  ratio=round(mean_ratio([r["ratio"] for r in group]),6)))
    save_csv(out/"sensitivity.csv",summary)
    print("40 toy arithmetic cases and",len(results),"placement decisions checked")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--src",type=Path,default=ROOT/"planning/results")
    p.add_argument("--out",type=Path,default=ROOT/"rerun/confirmation")
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if a.verify:
        with TemporaryDirectory() as tmp:
            experiment(a.src,Path(tmp))
            for f in Path(tmp).glob("*.csv"):
                assert f.read_bytes()==(a.src/"confirmation"/f.name).read_bytes(),f.name
    else:
        experiment(a.src,a.out)
