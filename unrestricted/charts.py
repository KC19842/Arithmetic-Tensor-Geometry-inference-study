"""Generate the two report diagrams without a plotting library."""
from pathlib import Path
from figures import Chart, NAVY, BLUE, GREEN, AMBER, PALE, GRAY, read

HERE=Path(__file__).resolve().parent


def draw(root):
    coverage=read(root/"results"/"coverage.csv")
    cpu=read(HERE/"operations"/"results"/"costs.csv")
    t=Chart("More rankings certified, no observed communication gain",
        "Left, unresolved comparisons out of 25,020 in each ranking. Right, CPU time relative to ordinary packing.",540)
    t.rect(28,105,495,364,PALE,14)
    t.rect(540,105,552,364,PALE,14)
    t.text(48,142,"Open comparisons",21,NAVY,700)
    for j,(mode,name) in enumerate((("price","Price only"),("mixed","Combined score"))):
        y=182+132*j
        t.text(48,y,name,17,GRAY,700)
        for i,(key,v,color) in enumerate((("v13","V13",GRAY),("centers","V14",GREEN))):
            r=next(k for k in coverage if k["mode"]==mode and k["method"]==key)
            n=int(r["open_pairs"])
            a=y+28+36*i
            t.text(48,a+6,v,16,color,700)
            t.rect(98,a-9,round(n/7000*320,2),18,color,3)
            t.text(496,a+6,f"{n:,}",17,color,700,"end")
    t.text(48,444,"36 of 556 winners still open in each ranking",17,NAVY,700)
    t.text(560,142,"Streamed reciprocal pairs",21,NAVY,700)
    t.text(560,169,"Two placements, two input laws, 31 paired blocks",16,GRAY)
    def x(v):
        return round(756+(float(v)-1)*142,2)
    for n in (1,1.5,2,2.5):
        t.line(x(n),202,x(n),444,GRAY if n==1 else "#d2dfe4",1)
        t.text(x(n),195,f"{n}×",14,GRAY,400,"middle")
    rows=[r for r in cpu if r["method"]=="stream"]
    assert len(rows)==8
    for j,r in enumerate(rows):
        c=AMBER if r["place"]=="B" else BLUE
        y=217+j*29+7*(j//4)
        t.text(560,y+5,"{:,}".format(int(r["n"])),15,GRAY)
        t.text(627,y+5,r["place"]+"   "+r["panel"],15,c,700)
        t.line(x(r["relative_lo"]),y,x(r["relative_hi"]),y,c,3)
        t.dot(x(r["relative"]),y,c,5)
        t.text(1072,y+5,f'{float(r["relative"]):.2f}×',15,c,700,"end")
    t.text(36,511,"A has colocated receivers. B has separate receivers. The intervals describe the median ratio on one CPU host.",17,GRAY)
    t.write(root/"comparison.svg")

    t=Chart("Which results depend on which assumptions?",
        "Each column reads down. The arrows indicate proof steps or experimental checks. Only the right column measures time.",588)
    blocks=[
        ("01   Ordinary price",BLUE,[
          ("Arithmetic subset ranks","ATG or determinant bound","plus matroid union"),
          ("Local maps","Entropy, local tags and span","give a one-site bound"),
          ("Arbitrary representatives","Signed restrictions and paid","transport give a star"),
          ("Fixed panel","Interval comparisons and","independent sign checks")]),
        ("02   Joint structures",GREEN,[
          ("Dyadic grid and norm","Exact decoding fixes the","target support inclusion"),
          ("Two routes","Count valuations on products","or test two cut matrices"),
          ("Price lower bounds","Integrate cuts for products","or extract a binary diagonal"),
          ("Optimal paired codes","Monomial products and the","binary ABC plus AB case")]),
        ("03   Finite computation",AMBER,[
          ("Reciprocal pair","Check the coefficient cap","and the scaled integer width"),
          ("Output condition","Bound carries after the","final contraction"),
          ("Conventional controls","Price messages, operations,","storage, setup and rounds"),
          ("CPU experiment","Compare packed and lifted","paths at equal output quality")])]
    for i,(heading,c,labels) in enumerate(blocks):
        x0=30+358*i
        t.text(x0+9,128,heading,20,c,700)
        for j,(h,a,b) in enumerate(labels):
            y=145+110*j
            if j:
                t.line(x0+168,y-21,x0+168,y-2,c,2)
                for u in (-1,1):
                    t.line(x0+168+6*u,y-9,x0+168,y-2,c,2)
            t.rect(x0,y,338,89,PALE,9)
            t.text(x0+18,y+26,h,18,NAVY,700)
            t.text(x0+18,y+51,a,16,GRAY)
            t.text(x0+18,y+72,b,16,GRAY)
    t.write(root/"dependencies.svg")
