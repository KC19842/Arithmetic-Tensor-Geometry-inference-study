"""Offline chart from the verified CSV records."""
from figures import Chart, NAVY, PALE, BLUE, AMBER, GREEN, GRAY, read


def draw(out,dest):
    rows=read(out/"limits.csv")
    witness=[r for r in read(out/"witnesses.csv") if r["method"]=="pure"]
    t=Chart("How much precision would preserve the planned rank?",
            "Minimum fractional bits for the target rank across the source cut. The modulus is fixed at 2²⁶.",566)
    t.rect(28,104,592,388,PALE,14)
    t.rect(640,104,452,388,PALE,14)
    t.text(46,140,"Bounds for 11 to 17 corrected labels",20,NAVY,700)
    for x,col,s in ((50,AMBER,"ATG lower"),(205,BLUE,"Combined lower"),(411,GREEN,"Construction")):
        t.dot(x+5,172,col)
        t.text(x+17,178,s,16,NAVY,600)
    def loc(k):
        return 130+16*(k-25)
    for j in (25,30,35,40,45,50,52):
        t.line(loc(j),208,loc(j),438)
        t.text(loc(j),461,j,15,GRAY,400,"middle")
    for i,r in enumerate(rows):
        y=218+35*i
        a,b,c=map(int,[r["atg"],r["combined"],r["grouped_upper"]])
        t.text(50,y+5,r["labels"],16,NAVY,700)
        if a<b:
            t.line(loc(a),y,loc(b),y,"#e4b399",3)
            t.dot(loc(a),y,AMBER,5)
        if b<c:
            t.line(loc(b),y,loc(c),y,"#76a8c7",4)
            t.dot(loc(b),y,BLUE,5)
            t.text(loc(b),y-9,b,14,BLUE,700,"middle")
        else:
            t.text(loc(b)-16,y+5,"52 exactly",15,GREEN,700,"end")
        t.dot(loc(c),y,GREEN)
    t.text(660,140,"Two V9 decisions, one decoder",20,NAVY,700)
    t.text(660,176,"First pair reversal",17,NAVY,700)
    t.text(660,206,"351 labels  ·  large confirmation, case 8",16,GRAY)
    t.text(660,243,f'{int(witness[1]["upper_b"]):,} bits',25,BLUE,700)
    t.text(660,270,f'Construction within {int(witness[1]["gap"])} bits of the rank bound',16,NAVY)
    t.line(660,293,1072,293)
    t.text(660,324,"First change of winner",17,NAVY,700)
    t.text(660,353,"3,024 labels  ·  small confirmation, case 16",16,GRAY)
    t.text(660,391,"About 1.49 × 10⁸⁶ bits",25,BLUE,700)
    t.text(660,422,"g64 wins at 3,023. At 3,024 g256 wins.",16,NAVY)
    t.text(660,465,"Both constructions are symbolic.",16,GREEN,700)
    t.text(36,536,"These bounds concern specified rank targets. Other ways to obtain the same order may require different precision.",17,NAVY)
    t.write(dest)
