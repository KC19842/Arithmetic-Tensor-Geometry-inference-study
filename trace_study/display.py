"""Draw the budget and one-swap results from the checked tables."""
from figures import Chart, read, NAVY, GRAY, BLUE, AMBER, GREEN, PALE


def draw(out, dest):
    rows = [r for r in read(out/"budget_ranges.csv") if r["method"] == "mixed"]
    assert rows[-1]["stop"] == "221099" and int(rows[-1]["start"]) < 25000
    doc = Chart("When the new error allowance changes the planner’s choice",
                "Logical prices for V6 traces. Each eligible label can use a numerical step and a modular correction.", 558)
    doc.rect(28,105,592,375,PALE,15)
    doc.rect(637,105,455,375,PALE,15)
    doc.text(48,141,"Changed winners on 170 archived workloads",20,NAVY,700)
    doc.text(48,171,"Joint vs. exact price, both combined with the hardware score",16,GRAY)
    for i in range(7):
        y = 389 - i*29
        doc.line(76,y,585,y)
        doc.text(62,y+5,i,15,GRAY,400,"end")

    def x(n):
        return round(76+509*n/25000,3)

    for k in range(0,25001,5000):
        doc.text(x(k),411,str(k//1000)+"k" if k else "0",15,GRAY,400,"middle")
    prev = None
    for r in rows:
        a,b = x(int(r["start"])),x(min(int(r["stop"])+1,25000))
        y = 389-29*int(r["top1"])
        if prev is not None and prev != y:
            doc.line(a,prev,a,y,BLUE,3)
        doc.line(a,y,b,y,BLUE,3)
        prev = y
    first = next(int(r["start"]) for r in rows if int(r["top1"]))
    assert first==3024
    doc.dot(x(first),360,BLUE,4)
    doc.text(328,440,"Maximum number of corrected labels",16,NAVY,700,"middle")
    doc.text(328,464,"One winner stays changed from 24,395 through 221,099.",15,GRAY,400,"middle")
    doc.text(657,141,"Swap two input rows",20,NAVY,700)
    doc.text(657,171,"All original V6 features remain identical.",16,GRAY)
    moves = read(out/"swap_differences.csv")
    for idx,row in enumerate(moves):
        x0 = 754 + idx*219
        doc.text(x0,209,("Before","After")[idx],17,NAVY,700,"middle")
        for j,color in enumerate((BLUE, AMBER)):
            left = x0-52
            right = x0+52
            a = 248+64*j
            b = 248+64*(j^idx)
            doc.line(left,a,right,b,color,3)
            doc.dot(left,a,color,6)
            doc.dot(right,b,color,6)
            doc.text(left-14,a+5,3*j,15,GRAY,600,"end")
            doc.text(right+14,b+5,4+3*(j^idx),15,GRAY,600)
        doc.text(x0,363,"g256 wins" if not idx else "g64 wins",19,GREEN,700,"middle")
        d = (float(row["delta_lo"])+float(row["delta_hi"]))/2
        doc.text(x0,390,f"{d:+.6f}".replace("-","−"),18,NAVY,700,"middle")
    doc.text(864,427,"Lines connect warps sharing a label.",15,GRAY,400,"middle")
    doc.text(864,452,"Difference in price, g256 minus g64",15,GRAY,400,"middle")
    doc.text(36,524,"The swap changes the joint price. A fitted quadratic rule can also reproduce the switch. No GPU time was measured.",17,NAVY)
    doc.write(dest)
