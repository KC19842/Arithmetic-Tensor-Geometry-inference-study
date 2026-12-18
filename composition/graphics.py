"""Create the decision and precision figure from the CSV evidence."""
from math import log2
from figures import Chart, BLUE, AMBER, GREEN, NAVY, GRAY, PALE, read


def draw(out,path):
    ranks=read(out/"ranks.csv")
    traces=read(out/"traces.csv")
    t=Chart("Can independent corrections share a decoder?",
        "The fractional precision needed to match the target rank depends on how the labels are encoded.",556)
    t.rect(28,103,598,383,PALE,14)
    t.rect(642,103,450,383,PALE,14)
    t.text(48,140,"Two sites, 16 symbols per label",21,NAVY,700)
    t.dot(56,172,AMBER)
    t.text(70,178,"Separate reciprocal blocks",16,NAVY)
    t.dot(320,172,BLUE)
    t.text(336,178,"Grouped construction",16,NAVY)
    def x(i):
        return 117+40*(i-1)
    def y(z):
        return round(414-17*log2(z/26),2)
    for z in (26,104,416,1664,6656,26624,106496):
        t.line(103,y(z),591,y(z))
        t.text(95,y(z)+5,f"{z:,}",14,GRAY,400,"end")
    for key,color in (("product_min_b",AMBER),("grouped_b",BLUE)):
        prev=None
        for r in ranks[:12]:
            m=int(r["m"])
            v=int(r[key])
            xx,yy=x(m),y(v)
            if prev:
                t.line(*prev,xx,yy,color,3)
            t.dot(xx,yy,color,4.5)
            if key=="grouped_b":
                t.text(xx,439,m,15,GRAY,400,"middle")
            prev=xx,yy
    t.text(x(10)-14,y(26598)-10,"26,598",15,AMBER,700,"end")
    t.text(x(10),y(26)-13,"26",15,BLUE,700,"middle")
    t.text(x(12),y(52)-13,"52",15,BLUE,700,"middle")
    t.text(322,468,"Labels corrected together  ·  bits on a log scale",16,NAVY,600,"middle")
    t.text(662,140,"What fits at 26 fractional bits?",21,NAVY,700)
    t.text(662,173,"Joint rank across the source cut",16,GRAY)
    for i in range(11):
        t.rect(664+i*36,192,29,23,GREEN if i<10 else AMBER,4)
        t.text(678+i*36,209,i+1,14,"white",700,"middle")
    t.text(663,242,"10 is attainable",17,GREEN,700)
    t.text(1069,242,"11 is excluded",17,AMBER,700,"end")
    t.line(663,264,1068,264)
    n=len(traces)
    same=sum(int(r["same_price_at_10"]) for r in traces)
    t.text(663,297,f"At ten corrections across {n:,} plans",18,NAVY,700)
    t.rect(664,318,400,19,AMBER,3)
    t.rect(664,318,round(400*same/n,3),19,BLUE,3)
    t.dot(672,366,BLUE)
    t.text(686,372,f"{same:,} also matched the spectral price",16,NAVY)
    t.dot(672,396,AMBER)
    t.text(686,402,f"{n-same:,} had a higher spectral price",16,NAVY)
    t.text(665,451,"Every tested ranking stayed unchanged.",17,GREEN,700)
    t.text(36,524,"The first archived reversal under independent decoding required 351 corrections. No GPU performance is inferred.",17,GRAY)
    t.write(path)
