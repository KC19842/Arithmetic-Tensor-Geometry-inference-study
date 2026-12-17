"""Generate the GitHub overview from the published CSV files with the standard library."""
import csv,math
from pathlib import Path
D=Path(__file__).resolve().parent/'results'
def read(path):
    with (D/path).open(newline='') as f:return list(csv.DictReader(f))

def build():
    data=read('fixed.csv')
    widths=[r for r in data if r['q']=='7']
    out=['''<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="482" viewBox="0 0 1040 482">
<title>Mathematical width and GPU time are different measurements</title>
<desc>Logical widths scale more slowly for majority factors. In the seven-bit parity experiment, the packed reduced factors beat packed ordinary factors but take longer than direct equality.</desc>
<rect width="1040" height="482" rx="14" fill="#f5f8f9"/>
<g font-family="Arial,sans-serif" fill="#172c3b">
<text x="33" y="43" font-size="25" font-weight="bold">Smaller factors help dense lookups. Direct comparison still wins.</text>
<text x="33" y="79" font-size="16">Logical channels per bank  ·  logarithmic scale</text>
<text x="545" y="79" font-size="16">GPU wall time  ·  32,768 queries  ·  microseconds</text>
<path d="M514 70 V413" stroke="#d0dcdf"/>
<g font-size="14" fill="#405665">''']
    x=lambda n:85+21.2*(int(n)-3)
    y=lambda w:343-18.8*math.log10(float(w))
    for w,label in ((1,'1'),(1e3,'1K'),(1e6,'1M'),(1e9,'1B'),(1e12,'1T')):
        yy=y(w)
        out.append(f'<path d="M85 {yy} H468" stroke="#ccdadf"/><text text-anchor="end" x="73" y="{yy+5}">{label}</text>')
    for n in range(3,22,2):
        out.append(f'<text x="{x(n)}" y="365" text-anchor="middle">{n}</text>')
    out.append('<text x="272" y="390" text-anchor="middle">Bits per field</text>')
    palette=['#697e91','#087569','#ad4c18']
    for i,(q,key,name) in enumerate([('7','blocked','V3'),('7','fixed_minimum','V4 mod 128'),('1','fixed_minimum','V4 mod 2')]):
        pts=[(x(r['n']),y(r[key])) for r in data if r['q']==q]
        color=palette[i]
        line=' '.join(f'{a:.1f},{b:.1f}' for a,b in pts)
        out.append(f'<polyline fill="none" stroke="{color}" stroke-width="3" points="{line}"/>')
        for a,b in pts:
            out.append(f'<circle cx="{a:.1f}" cy="{b:.1f}" fill="{color}" r="3.2"/>')
        xx=[90,173,328][i]
        out.append(f'<rect x="{xx}" y="101" width="12" height="12" fill="{color}"/><text x="{xx+18}" y="112">{name}</text>')
    medians=read('timing/summary.csv')
    out.append('<text x="545" y="111">7-bit fields  ·  parity  ·  broad inputs  ·  first campaign</text>')
    for i,(method,label) in enumerate([('ordinary_packed','Ordinary'),('reduced_packed','Reduced'),('direct','Direct')]):
        t=156+73*i
        out.append(f'<text x="545" y="{t+13}" font-weight="bold">{label}</text>')
        for j,seed in enumerate(('52813','92761')):
            row,=[r for r in medians if r['method']==method and r['seed']==seed and
                  r['clock']=='wall' and r['panel']=='broad' and r['q']=='1' and r['n']=='7']
            us=1000*float(row['ms'])
            yy=t-10+j*21
            assert 0<us<236
            out.append(f'<rect x="625" y="{yy}" width="{1.52*us:.2f}" height="16" rx="2" fill="{palette[j]}"/><text x="{635+1.52*us:.1f}" y="{yy+13}">{us:.1f}</text>')
    out.append('''<rect x="632" y="365" width="12" height="12" fill="#697e91"/><text x="650" y="376">Seed 52813</text>
<rect x="777" y="365" width="12" height="12" fill="#087569"/><text x="795" y="376">Seed 92761</text>
</g>
<path d="M33 406 H1007" stroke="#c7d5da"/>
<text x="33" y="435" font-size="16">Left · Exact widths for the specified bank matrices. The 21-bit factors were counted analytically.</text>
<text x="33" y="461" font-size="16">Right · Both factor arrays are bit-packed. Bars show median wall times on one RTX 4060 Laptop GPU.</text>
</g></svg>''')
    return '\n'.join(out)

if __name__=='__main__':
    (D/'overview.svg').write_text(build(),encoding='utf8',newline='\n')
