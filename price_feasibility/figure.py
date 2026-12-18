"""Make the report plot from the checked search and coverage tables."""
from figures import Chart, NAVY, BLUE, GREEN, AMBER, PALE, GRAY, read


def draw(out,dest):
    cases=read(out/"challenge.csv")
    hits=[r for r in cases if r["kind"]=="reversal"]
    ordered=sorted(hits,key=lambda r:int(r["old_lo"]))
    cov=[r for r in read(out/"coverage.csv") if r["panel"]=="all" and r["method"]=="joint"]
    assert len(hits)==24 and hits[0]["repeated_pairs"]=="21"
    t=Chart("A change of winner at 26 fractional bits",
        "Each column is one synthetic workload. The difference is the geometric price of g256 minus that of g64.",568)
    t.rect(28,104,628,388,PALE,14)
    t.rect(672,104,420,388,PALE,14)
    t.text(48,140,"24 switches among 592,961 patterns",20,NAVY,700)
    t.dot(55,168,BLUE)
    t.text(68,174,"Exact",16,NAVY)
    t.dot(159,168,GREEN)
    t.text(172,174,"Both errors, one-site optimum",16,NAVY)
    t.text(633,174,"g64 wins above 0",15,GRAY,400,"end")
    for i in range(-2,3):
        y=308-i*52
        t.line(109,y,633,y,GRAY if not i else "#dbe3e8",2 if not i else 1)
        t.text(95,y+5,("+" if i>0 else "")+f"{i*.03:.2f}" if i else "0",15,GRAY,400,"end")
    for i,r in enumerate(ordered):
        x=119+22*i
        a=308-52*int(r["old_lo"])/30000
        b=308-52*int(r["site_hi"])/30000
        t.line(x,round(a,2),x,round(b,2),"#91aab2",2)
        t.dot(x,round(a,2),BLUE)
        t.dot(x,round(b,2),GREEN)
    t.text(49,447,"The joint upper bounds also give g256 a strict win",17,GREEN,700)
    t.text(49,471,"when all ten plans may use unrestricted tensors.",17,GREEN,700)
    t.text(692,140,"Earlier workloads",20,NAVY,700)
    t.text(692,172,"556 inputs · 25,020 pairs per ranking",17,GRAY)
    t.text(692,214,"One-site transformations",18,NAVY,700)
    t.text(692,243,"Every order agrees with the exact score.",16,NAVY)
    t.line(692,268,1072,268)
    t.text(692,301,"Unrestricted tensors",18,NAVY,700)
    t.text(692,328,"Pairs still open under the current bounds",16,GRAY)
    for i,key in enumerate(("price","mixed")):
        r=next(k for k in cov if k["mode"]==key)
        y=361+38*i
        n=int(r["unresolved"])
        t.text(692,y+6,("Price","Combined")[i],16,NAVY)
        t.rect(785,y-8,round(n/6653*189,2),16,AMBER,3)
        t.text(1068,y+6,f"{n:,}",17,AMBER,700,"end")
    t.text(692,451,"An open pair has no certified order.",16,NAVY,700)
    t.text(36,535,"A conventional paired code selects the same winners on all 24 examples. These comparisons measure no elapsed time.",17,NAVY)
    t.write(dest)
