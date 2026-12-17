"""Regenerate the results overview from the quality and timing CSVs."""
from pathlib import Path
from analyze import read
from model import PANELS,SEEDS

root=Path(__file__).resolve().parent
src=root/'results/device'

def build():
    quality=read(src,'quality')
    comparisons=read(src,'comparisons')
    result=['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 525">
<title>Effects of folding channels and changing the retrieval implementation</title>
<desc>On a targeted collision set the exact head is correct on 1024 of 1024 handwritten queries. Folding channels lowers that to 293. The other four streams give identical answers. Timings for the exact head and direct comparison largely overlap.</desc>
<rect width="1000" height="525" fill="#f3f6f8" rx="16"/>
<g font-family="Arial, sans-serif" fill="#142f43">
<text x="34" y="45" font-size="26" font-weight="bold">The global error limit misses a concentrated failure</text>
<text x="34" y="76" font-size="17">Handwritten identifier matching   /   21-bit fields   /   1,024 query positions per stream across two seeds</text>
<text x="203" y="126" font-size="17" font-weight="bold">Correct decisions</text>
<text x="394" y="126" font-size="16" fill="#006a64">Exact</text><text x="474" y="126" font-size="16" fill="#ab461b">Folded</text>
<text x="618" y="126" font-size="17" font-weight="bold">Exact banks / direct comparison</text>
<path d="M780 154 V424" stroke="#718391" stroke-width="1.5" stroke-dasharray="4 4"/>
<g font-size="14"><text x="616" y="151">0.96×</text><text x="765" y="151">1.00×</text><text x="907" y="151">1.04×</text></g>''']
    names=['Repeated batch','Half retained','Related writing','Independent','Targeted collision']
    def x(t):
        u=float(t)
        assert .96<=u<=1.04
        return 780+3600*(u-1)
    for i,p in enumerate(PANELS):
        y=184+54*i
        result.append(f'<text x="34" y="{y+7}" font-size="17">{names[i]}</text>')
        for j,m in enumerate(['banks','fold_banks']):
            a=[r for r in quality if r['method']==m and r['panel']==p]
            right=sum(int(r['correct']) for r in a)
            total=sum(int(r['queries']) for r in a)
            color=['#00766e','#ba5223'][j]
            pos=y-15+19*j
            result.append(f'<rect x="203" y="{pos}" width="265" height="13" fill="#dfe6ea"/><rect x="203" y="{pos}" width="{265*right/total:.3f}" height="13" fill="{color}"/><text x="481" y="{pos+13}" fill="{color}" font-size="15">{right/total:.1%}</text>')
            r,=[v for v in comparisons if v['panel']==p and v['clock']=='wall' and v['context']=='online'
                and v['contrast']=='banks/direct' and int(v['seed'])==SEEDS[j]]
            t=pos+6
            fill=['#284766','#517cae'][j]
            result.append(f'<path d="M{x(r["lo"]):.2f} {t} H{x(r["hi"]):.2f}" stroke="{fill}" stroke-width="2.5"/><circle cx="{x(r["ratio"]):.2f}" cy="{t}" r="5" fill="{fill}"/>')
    result.append('''<path d="M34 443 H966" stroke="#c2d1dc"/>
<text x="34" y="473" font-size="16">Left · Task accuracy against the original digit labels. Error is concentrated in two second-field values.</text>
<text x="34" y="500" font-size="16">Right · Online wall-time ratios, seeds 30491 and 71707 with paired 95% intervals. Below 1 favors banks.</text></g></svg>''')
    return '\n'.join(result)

if __name__=='__main__':
    (root/'results/overview.svg').write_text(build(),encoding='utf8',newline='\n')
