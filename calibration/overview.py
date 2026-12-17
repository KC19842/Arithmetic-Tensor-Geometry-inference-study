"""A GitHub-renderable overview of the final equal-key experiment."""
import csv
from pathlib import Path

here = Path(__file__).resolve().parent
with (here/'results/shapes/comparisons.csv').open(newline='') as src:
    data = {(r['panel'],r['seed']):r for r in csv.DictReader(src)
            if r['contrast']=='late/early' and r['n']=='21' and r['hot']=='0'}
assert len(data)==6
parts = ['''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 940 375">
<title>Cold calibration, 21-bit fields, RTX 4060 Laptop GPU</title>
<desc>Applying the width cutoff early saves about five milliseconds under a tight error budget only. Both seeds agree.</desc>
<rect width="940" height="375" fill="#f5f8fa" rx="15"/>
<g font-family="Arial,sans-serif" fill="#132f42">
<text x="30" y="40" font-size="24" font-weight="bold">When does checking the bound first save work?</text>
<text x="30" y="68" font-size="16">Empty timing table   ·   21-bit fields   ·   RTX 4060 Laptop GPU   ·   21 paired trials per seed</text>
<g font-size="15" font-weight="bold">
<text x="30" y="107">ERROR BUDGET</text><text x="177" y="107">SEED</text>
<text x="265" y="107">MEDIAN WALL TIME (ms)</text>
<text x="733" y="107" fill="#526c85">LATE</text><text x="825" y="107" fill="#006f60">EARLY</text></g>''']
for i,(panel,label) in enumerate([('tight','Tight'),('loose','Loose'),('shared','Shared')]):
    y=137+67*i
    parts.append(f'<text x="30" y="{y+12}" font-size="18" font-weight="bold">{label}</text>')
    parts.append(f'<text x="30" y="{y+32}" font-size="15">{["1/1024","1/128","Both"][i]}</text>')
    for j,seed in enumerate(('18337','41047')):
        t=y+j*27
        parts.append(f'<text x="177" y="{t+7}" font-size="16">{seed}</text>')
        for k,(key,color,x) in enumerate([('reference_ms','#526c85',733),('early_ms','#007e6b',825)]):
            v=float(data[panel,seed][key])
            parts.append(f'<rect x="265" y="{t-8+10*k}" width="{v*24:.2f}" height="8" rx="2" fill="{color}"/>')
            parts.append(f'<text x="{x}" y="{t+7}" font-size="17" fill="{color}">{v:.2f}</text>')
parts.append('''<text x="30" y="349" font-size="16">The same cutoff is applied after profiling (late) or before profiling (early). Both return the same width keys.</text>
</g></svg>''')
(here/'overview.svg').write_text('\n'.join(parts), encoding='utf8',newline='\n')
