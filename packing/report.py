"""Direct V5 byte versus nibble kernels. No planner is imported."""
from pathlib import Path
import sys
import argparse
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"phase2"))
from evidence import (ROOT, load, definitions, np, checked, intervals, SELECTION, common, save_csv)


def analyze(folder,out):
    info,res,caps,times=load("packing",folder)
    jobs=definitions("packing")
    model=dict(np.load(ROOT/"scores/results/model.npz",allow_pickle=False))
    results=[]
    for k,job in enumerate(jobs):
        h,n,kind,s=job
        checked(model,jobs,caps,k,["packed","byte"])
        a,b=[times[k][key][SELECTION:] for key in ("byte","packed")]
        speed,lo,hi=intervals(a[:,0]/b[:,0])
        host,hlo,hhi=intervals(a[:,1]/b[:,1])
        results.append(dict(**common(k,job),byte_table=3*(1<<2*h),packed_table=3*(1<<2*h)//2,
                       device_buffers_packed=20*n+3*(1<<2*h)//2,byte_us=np.median(a[:,0]),
                       packed_us=np.median(b[:,0]),packed_Mqps=round(float(n/np.median(b[:,0])),6),
                       ratio=speed,lo=lo,hi=hi,host_byte_us=np.median(a[:,1]),
                       host_packed_us=np.median(b[:,1]),host_ratio=host,host_lo=hlo,host_hi=hhi))
    out.mkdir(exist_ok=True,parents=True)
    save_csv(out/"comparison.csv",results)
    for h in (7,8,9):
        group=[r for r in results if r["h"]==h]
        print(h,"range",min(r["ratio"] for r in group),max(r["ratio"] for r in group),
              "GPU, host medians",np.median([r["ratio"] for r in group]),np.median([r["host_ratio"] for r in group]),
              "GPU and host lower bounds >1",sum(r["lo"]>1 for r in group),sum(r["host_lo"]>1 for r in group))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    p.add_argument("--folder",type=Path,default=ROOT/"packing/results/packing")
    p.add_argument("--out",type=Path,default=ROOT/"rerun/packing")
    args=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    if args.verify:
        with tempfile.TemporaryDirectory() as tmp:
            analyze(args.folder,Path(tmp))
            assert (Path(tmp)/"comparison.csv").read_bytes()==(args.folder/"comparison.csv").read_bytes()
            print("Packing replay passed")
    else:
        analyze(args.folder,args.out)
