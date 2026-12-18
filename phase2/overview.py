"""Rebuild publication figures and compact summary statistics solely from saved rows."""
import argparse
import json
import tempfile
from collections import Counter
from html import escape
from xml.etree import ElementTree
from cases import ROOT,Path,np,read,save_csv


def gm(a):
    return round(float(np.exp(np.log(list(a)).mean())),6)


def median(a,k):
    return round(float(np.median([float(r[k]) for r in a])),6)


def stratified(rows,k):
    # A cluster is one depth and input pattern. Keep seeds and sizes together.
    clusters={}
    for r in rows:
        clusters.setdefault((r["h"],r["kind"]),[]).append(np.log(float(r[k])))
    arr=np.array([np.mean(z) for z in clusters.values()])
    rng=np.random.default_rng(8162)
    draws=np.exp(np.mean(rng.choice(arr,(10000,len(arr))),axis=1))
    return dict(point=gm(float(r[k]) for r in rows),
                interval=[round(float(v),6) for v in np.quantile(draws,[.025,.975])])


def neural(src):
    result={}
    for d in ("neural","neural32"):
        rows=read(src/d/"summary.csv")
        result[d]={}
        for mode in ("images","catalog"):
            segment=[r for r in rows if r["mode"]==mode and r["plan"]=="packed" and r["n"]=="8192"]
            z={k:median(segment,k) for k in ("gpu_us","host_us","gpu_ratio","host_ratio")}
            z["cases"]=len(segment)
            result[d][mode]=z
        result[d]["catalog_build_us"]=median(read(src/d/"catalog.csv"),"gpu_us")
        result[d]["event_count"]=len(read(src/d/"events.csv"))
    return result


def resources(src):
    rows=read(src/"targets/resources.csv")
    if (src/"fold_targets").is_dir():
        rows+=read(src/"fold_targets/resources.csv")
    assert all(int(r["spill_stores"])==int(r["spill_loads"])==0 for r in rows)
    symbols={}
    for s in sorted({r["symbol"] for r in rows}):
        regs=[int(r["registers"]) for r in rows if r["symbol"]==s]
        symbols[s]=[min(regs),max(regs)]
    return dict(records=len(rows),targets=len({r["sm"] for r in rows}),spills=0,registers=symbols)


class Plot:
    def __init__(self,w,h,title,description):
        self.elements=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img">',
                       f'<title>{escape(title)}</title>',f'<desc>{escape(description)}</desc>',
                       '<style>text{font-family:Arial,Helvetica,sans-serif;font-variant-numeric:tabular-nums}</style>']
        self.rect(0,0,w,h,"#f8fafc")
        self.label(34,43,title,25,True)
        self.label(34,71,description,15,False,"#53667a")
    def label(self,x,y,value,size=15,bold=False,color="#172e46",align="start"):
        self.elements.append(f'<text x="{x}" y="{y}" font-weight="{700 if bold else 400}" font-size="{size}" fill="{color}" text-anchor="{align}">{escape(str(value))}</text>')
    def rect(self,x,y,w,h,fill,r=0):
        self.elements.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}"/>')
    def save(self,path):
        content="\n".join(self.elements+["</svg>",""])
        ElementTree.fromstring(content)
        path.write_text(content,encoding="utf8",newline="\n")


def packing(src,out):
    rows=read(src/"results/packing/comparison.csv")
    decisions=read(src/"adaptive/decision.csv")
    base=read(src/"adaptive/summary.csv")
    summary=dict(neural=neural(src),compiler=resources(src),depth={},scaling=[])
    for h in ("7","8","9"):
        group=[r for r in rows if r["h"]==h]
        summary["depth"][h]=dict(speedup=median(group,"ratio"),host=median(group,"host_ratio"),
            range=[min(float(r["ratio"]) for r in group),max(float(r["ratio"]) for r in group)],
            wins=sum(float(r["lo"])>1 for r in group),
            losses=sum(float(r["hi"])<1 for r in group),host_wins=sum(float(r["host_lo"])>1 for r in group))
        for n in ("8192","131072","524288"):
            g=[r for r in group if r["n"]==n]
            assert len(g)==8
            summary["scaling"].append(dict(bits=int(h)*3,n=int(n),gpu=median(g,"ratio"),host=median(g,"host_ratio")))
    summary["adaptive"]={k:stratified(decisions,k) for k in ("packed_over_plan","host_ratio",
                          "ratio_1","ratio_10","ratio_100","ratio_1000","vs_best")}
    summary["adaptive"].update(choices=dict(Counter(r["choice"] for r in decisions)),
        choose_us=median(decisions,"decision_us"),unconditional_triangle=stratified(
        [r for r in base if r["plan"]=="triangular"],"packed_over_plan"))
    plot=Plot(1000,584,"Four-bit packing helps most at 24 bits per code",
              "Median paired byte time divided by packed time across eight cases per row. Higher is faster. RTX 4060 Laptop GPU.")
    for x,s in ((35,"Code"),(137,"Queries"),(272,"GPU score only"),(701,"Including host transfers")):
        plot.label(x,115,s,15,True)
    for x,unit in ((272,128),(701,145)):
        plot.rect(x+unit,134,1,374,"#b4c3d2")
        plot.label(x+unit,535,"1×",13,False,"#425f81","middle")
    for i,r in enumerate(summary["scaling"]):
        y=151+i*39+(i//3)*10
        if i%3==0:
            plot.label(35,y+3,f'{r["bits"]} bits',15,True)
        plot.label(218,y+3,f'{r["n"]:,}',15,False,"#41556a","end")
        for x,unit,k,c in ((272,128,"gpu","#007b73"),(701,145,"host","#395e8f")):
            a=r[k]
            plot.rect(x,y-13,a*unit,19,c,2)
            plot.label(x+a*unit+10,y+2,f"{a:.3f}×",14,True)
    plot.label(34,563,"Each group uses two fresh seeds for held-out pairs, uniform codes, repeated blocks and a fixed anchor pair.",14,False,"#53667a")
    plot.save(out/"overview.svg")
    return summary


def planning(src,out):
    conf=read(src/"results/confirmation/summary.csv")
    live=read(src/"results/live/summary.csv")
    contrast=read(src/"results/confirmation/contrasts.csv")
    summary=dict(neural=neural(src),compiler=resources(src),
                 combined=[v for v in contrast if v["rule"]=="combined" and v["metric"]=="gpu_us"])
    # Also identify a tie as a top-five hit if any best plan is retained.
    for row in conf:
        assert int(row["within5"])<=int(row["coverage_5pct"])
    lookup={r["rule"]:r for r in conf}
    actual={r["method"]:r for r in live}
    plot=Plot(1040,540,"A simple reuse check matched the combined planner",
              "Each method could profile three packed schedules. The two panels use different workloads on the same GPU.")
    for x,label in ((33,"Planner"),(304,"Within 5% of best, out of 96"),(699,"Median startup, 36 cases")):
        plot.label(x,122,label,16,True)
    names=[("guard","Stride reuse check"),("combined","Hardware + geometry"),
           ("replacement","Hardware + distinct cells"),("geometry","Geometry alone"),
           ("prior","Pilot timing order"),("random","Random order"),("hardware","Hardware model alone")]
    for j,(key,title) in enumerate(names):
        y=161+j*44
        a=int(lookup[key]["within5"])
        b=float(actual[key]["startup_us"])/1000
        plot.label(33,y+5,title,15,key in ("combined","guard"))
        for x,value,unit,s in ((304,a,3.04,str(a)),(699,b,1.23,f"{b:.1f} ms")):
            c={"guard":"#007b73","combined":"#395e8f"}.get(key,"#9caec1")
            plot.rect(x,y-12,value*unit,22,c,3)
            plot.label(x+value*unit+8,y+4,s,15,True)
    plot.label(33,483,"Higher counts on the left and shorter startup times on the right are better. Startup includes compilation and tuning.",14,False,"#53667a")
    plot.label(33,510,"Exact arithmetic and Euclidean geometry ranked the same schedules. Their results share one row.",14,False,"#53667a")
    plot.save(out/"overview.svg")
    return summary


def build(branch,src,out):
    out.mkdir(exist_ok=True,parents=True)
    value=(packing if branch=="packing" else planning)(src,out)
    (out/"overview.json").write_text(json.dumps(value,indent=2)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("branch",choices=("packing","planning"))
    p.add_argument("--verify",action="store_true")
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    src=ROOT/a.branch
    if a.verify:
        with tempfile.TemporaryDirectory() as tmp:
            build(a.branch,src,Path(tmp))
            for f in Path(tmp).glob("overview.*"):
                assert f.read_bytes()==(src/f.name).read_bytes(), f
    else:
        build(a.branch,src,a.out or ROOT/"rerun"/a.branch)
