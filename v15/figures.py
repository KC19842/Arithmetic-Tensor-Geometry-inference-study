"""Release plots. SVG text and vectors only. Rebuilt from CSV for byte comparison."""
from xml.sax.saxutils import escape
from xml.etree import ElementTree
from support import HERE,rows,compare_or_write,require

NAVY="#162c46"
GRAY="#495f73"
GRID="#d7e2ea"
BLUE="#285992"
TEAL="#007969"
GOLD="#ac4d14"
SRCDIR=HERE/"results"


class Plot:
    def __init__(self,title,description,height):
        self.s=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1120 {height}" width="1120" height="{height}" role="img" aria-labelledby="title desc">',
                f'<title id="title">{escape(title)}</title><desc id="desc">{escape(description)}</desc>',
                '<rect width="100%" height="100%" fill="#ffffff"/>',
                '<g font-family="Arial, Helvetica, sans-serif" fill="#162c46">']

    def label(self,x,y,value,size=16,color=NAVY,weight=400,anchor="start"):
        self.s.append(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(value))}</text>')

    def line(self,x1,y1,x2,y2,color=GRID,width=1,dash=""):
        stroke=f' stroke-dasharray="{dash}"' if dash else ""
        self.s.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{width}"{stroke}/>')

    def dot(self,x,y,c,r=5):
        self.s.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{c}" stroke="white" stroke-width="1.2"/>')

    def box(self,x,y,w,h,color):
        self.s.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>')

    def finish(self,path):
        xml="\n".join(self.s+["</g>","</svg>",""])
        ElementTree.fromstring(xml)
        path.write_text(xml,encoding="utf8",newline="\n")


def crossover(out):
    plot=Plot("The preferred block size depends on the batch and pattern",
              "The mixed 128 to 256 thread time ratio rises from 0.972 at 8192 to 1.084 at 131072. At the smaller size pairs already favor 256.",560)
    plot.label(42,38,"Which block size wins when the sampled input stays the same?",28,NAVY,700)
    plot.label(42,69,"Depth 8   /   Repeated 2,048-row block   /   32 confirmation seeds   /   RTX 4060 Laptop GPU",18,GRAY)
    plot.label(42,112,"Device time with 128 threads divided by time with 256",17,NAVY,700)
    data=rows(SRCDIR/"engineering/sizes.csv")
    x=lambda i:130+185*i
    y=lambda a:145+(1.14-a)*1220
    for k in range(90,115,4):
        yy=y(k/100)
        plot.line(101,yy,910,yy,GRID)
        plot.label(88,yy+5,f"{k/100:.2f}",15,GRAY,400,"end")
    plot.line(101,y(1),910,y(1),NAVY,1.5,"5 4")
    plot.label(88,y(1)+5,"1.00",15,NAVY,700,"end")
    plot.label(934,y(1)+5,"Equal time",15,GRAY)
    for i,n in enumerate((8192,16384,32768,65536,131072)):
        plot.label(x(i),468,f"{n:,}",16,NAVY,400,"middle")
    plot.label(500,494,"Queries per batch",16,GRAY,400,"middle")
    for name,label,color,shift in [("pairs","Pairs",TEAL,6),("repeat256","Repeat256",GOLD,-6),("target","Equal mix",BLUE,0)]:
        v=[r for r in data if r["h"]=="8" and r["arm"]=="tiled" and r["pattern"]==name]
        require(len(v)==5)
        for i,r in enumerate(v):
            xp,yp=x(i)+shift,y(float(r["ratio"]))
            if i:
                plot.line(x(i-1)+shift,prev,xp,yp,color,3 if name=="target" else 2,
                          "" if name=="target" else ("7 4" if name=="pairs" else "2 3"))
            prev=yp
            yl,yh=y(float(r["lo"])),y(float(r["hi"]))
            plot.line(xp,yl,xp,yh,color,1.5)
            for yy in (yl,yh):
                plot.line(xp-5,yy,xp+5,yy,color,1.5)
            plot.dot(xp,yp,color,6 if name=="target" else 5)
        plot.label(934,prev+6,label,18,color,700)
    plot.label(42,537,"Below 1 favors 128 threads. Above 1 favors 256. Whiskers show pointwise 95% seed intervals.",17,GRAY)
    plot.finish(out/"crossover.svg")


def setup(out):
    p=Plot("Setup dominates the price comparison",
           "Across 64 host-to-host batches adding price increases median wall time at both probe budgets. The device effect is small.",486)
    p.label(42,40,"Pricing the sample dominates setup on this implementation",28,NAVY,700)
    p.label(42,71,"Median milliseconds for 64 host-to-host batches including setup   /   Depth 8   /   320 cases",18,GRAY)
    p.label(255,116,"Time per invocation, ms",16,NAVY,700)
    x=lambda a:255+7.7*a
    for t in range(0,101,20):
        p.line(x(t),153,x(t),424)
        p.label(x(t),143,t,15,GRAY,400,"middle")
    data=rows(SRCDIR/"engineering/wall_summary.csv")
    for i,(b,method,title) in enumerate([("0","period","Fitted, no probes"),("0","plus","Add price"),("3","hn","Fitted, three probes"),("3","plus","Add price")]):
        r=next(k for k in data if k["method"]==method and k["probes"]==b)
        t=float(r["total_us"])/1000
        yy=185+62*i+(28 if i>=2 else 0)
        p.label(42,yy+6,title,18,NAVY,700 if method!="plus" else 400)
        p.box(x(0),yy-16,x(t)-x(0),32,GOLD if method=="plus" else TEAL)
        p.label(x(t)+12,yy+6,f"{t:.2f}",18,NAVY,700)
    p.line(42,294,1060,294)
    p.label(42,462,"Common module compilation is excluded. Each budget compares the same fitted rule with and without price.",16,GRAY)
    p.finish(out/"setup.svg")


def margins(out):
    p=Plot("The 36 unresolved winners are certified",
           "Sorted lower bounds on the difference between the losing plan and the winner. The smallest is 0.18045.",510)
    p.label(42,39,"How much room remains between the two candidates?",28,NAVY,700)
    p.label(42,70,"Certified minimum price gap after rounding   /   36 archived cases   /   Logarithmic scale",18,GRAY)
    import math
    x=lambda i:115+26*i
    y=lambda value:415-78*math.log10(value/.1)
    for value in (.1,1,10,100):
        p.label(88,y(value)+5,f"{value:g}",15,GRAY,400,"end")
        p.line(98,y(value),1054,y(value))
    v=rows(SRCDIR/"traces/winners.csv")
    require(len(v)==36)
    for i,row in enumerate(v):
        color=TEAL if row["winner"]=="g64" else BLUE
        pos=y(int(row["padded_margin_floor_micro"])/1e6)
        p.line(x(i),y(.1),x(i),pos,color,2)
        p.dot(x(i),pos,color,6)
    for i,(name,color) in enumerate([("64 wins on 24 inputs",TEAL),("256 wins on 12 inputs",BLUE)]):
        p.dot(114+i*244,117,color,6)
        p.label(128+i*244,123,name,16,color,700)
    p.label(770,123,"Smallest gap   0.18045",17,NAVY,700)
    p.label(540,452,"Archived cases ordered by certified margin",17,GRAY,400,"middle")
    p.label(42,489,"Each gap is the other plan’s lower bound minus the winner’s feasible upper bound and the rounding allowance.",16,GRAY)
    p.finish(out/"margins.svg")


def run(out):
    crossover(out)
    setup(out)
    margins(out)


if __name__=="__main__":
    compare_or_write(run,HERE/"figures")
