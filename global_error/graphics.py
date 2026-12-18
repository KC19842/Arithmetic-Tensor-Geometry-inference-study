"""Figures generated from certified integer and interval results."""
from math import log2
from figures import Chart, NAVY, PALE, GRAY, GREEN, BLUE, AMBER, read


def placements(out,path):
    charts = [r for r in read(out/"placements.csv") if r["name"]=="opposite"]
    cases = sum(int(r["workloads"]) for r in read(out/"panels.csv"))
    fig = Chart("One global correction can change the best placement",
                "Two binary labels connect A to B and B to C. Only A moves. Lower price wins in each column.", 546)
    fig.rect(28,109,510,338,PALE,14)
    fig.rect(552,109,540,338,PALE,14)
    fig.text(50,144,"The same two connections",20,NAVY,700)
    fig.text(575,144,"Two candidates, three objectives",20,NAVY,700)
    for i,row in enumerate(charts):
        a,b,c = [int(row[k]) for k in ("A","B","C")]
        xa,xb,xc = [111+24*n+144 for n in (a,b,c)]
        y = 231+i*147
        fig.text(50,y+6,row["plan"],20,NAVY,700)
        fig.line(95,y,496,y,"#9eb5bf",2)
        fig.parts.append(f'<path d="M {xa} {y-5} Q {(xa+xb)/2} {y-92} {xb} {y-5}" fill="none" stroke="{BLUE}" stroke-width="3"/>')
        fig.parts.append(f'<path d="M {xb} {y+5} Q {(xb+xc)/2} {y+64} {xc} {y+5}" fill="none" stroke="{AMBER}" stroke-width="3"/>')
        for x,name,val in ((xa,"A",a),(xb,"B",b),(xc,"C",c)):
            fig.dot(x,y,NAVY,6)
            dx = (22 if i==0 else -22) if name=="B" else (-18 if i==1 and name=="C" else 0)
            fig.text(x+dx,y+24 if name=="A" else y-16,f"{name} {val}",15,NAVY,700,"middle")
    cols = [(695,"Exact","exact"),(840,"Joint price","joint"),(1002,"Joint path","path")]
    for x,title,key in cols:
        fig.text(x,197,title,16,GRAY,600,"middle")
        vals = [float(v[key+"_lo"]) for v in charts]
        for i,v in enumerate(vals):
            y = 241+59*i
            if v==min(vals):
                fig.rect(x-62,y-27,124,40,"#dcefe9",8)
            fig.text(x,y,f"{v:.4f}",19,GREEN if v==min(vals) else NAVY,700,"middle")
    for i,r in enumerate(charts):
        fig.text(585,241+i*59,r["plan"],18,NAVY,700)
    fig.text(577,363,"Q wins with the joint spectral price.",18,GREEN,700)
    fig.text(577,397,"The conventional path cost still favors P.",17,NAVY)
    fig.text(36,483,f"On all {cases} trace inputs, allowing one global correction preserves every ranking.",18,NAVY,700)
    fig.text(36,516,"The small example shows mathematical separability. Neither price represents measured GPU time.",17,GRAY)
    fig.write(path)


def scaling(out,path):
    rows = read(out/"scaling.csv")
    d = [2,4,8,16,32,64]
    fig = Chart("Larger alphabets require finer placement differences",
                "First integer span of the chain that loses to two parallel labels under a global correction limit.", 510)
    fig.rect(28,104,1064,344,PALE,14)
    for i,(color,label) in enumerate(((BLUE,"One grid step"),(AMBER,"Up to d − 1 steps"))):
        fig.dot(215+i*258,139,color,6)
        fig.text(232+i*258,145,label,17,NAVY,700)
    for y in (4,16,64,256,1024,4096,16384):
        top = 410-round(15*log2(y),2)
        fig.line(118,top,1026,top)
        fig.text(100,top+5,f"{y:,}",14,GRAY,400,"end")
    for j in range(2):
        prev = None
        color = (BLUE,AMBER)[j]
        for i,n in enumerate(d):
            k = 1 if j==0 else n-1
            row = next(r for r in rows if int(r["d"])==n and int(r["K"])==k)
            v = int(row["chain_span"])
            x,y = 142+169*i,410-round(15*log2(v),2)
            if prev:
                fig.line(*prev,x,y,color,3)
            fig.dot(x,y,color,5)
            if not (j==1 and i==0):
                fig.text(x,y-12 if not j else y+23,f"{v:,}",15,color,700,"middle")
            if not j:
                fig.text(x,429,n,16,NAVY,700,"middle")
            prev = x,y
    fig.text(38,485,"Horizontal axis shows alphabet size d. Vertical scale is logarithmic. Every threshold uses integer powers.",17,GRAY)
    fig.write(path)
