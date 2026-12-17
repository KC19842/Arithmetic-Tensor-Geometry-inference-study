"""Generate a standalone, script-free visualization from the archived CSV files."""
import csv, json
from pathlib import Path

here = Path(__file__).resolve().parent
out = here / 'results'
with (out/'shapes/comparisons.csv').open(newline='') as f:
    rows = list(csv.DictReader(f))
with (out/'gpu_ablations.csv').open(newline='') as f:
    counts = {(r['n'],r['panel']):r for r in csv.DictReader(f)}
errors = json.loads((out/'math.json').read_text())['per_epsilon']
cases = [('21','tight'),('19','tight'),('21','loose'),('19','loose'),('21','shared'),('19','shared')]
labels = dict(tight='Tight',loose='Loose',shared='Shared')
style = """
*{box-sizing:border-box}body{margin:0;background:#f3f5f6;color:#142738;font:16px/1.5 system-ui,sans-serif}
main{width:min(960px,94%);margin:2rem auto}aside,section{background:white;padding:clamp(16px,4vw,36px);border:1px solid #d8dee3;border-radius:15px;margin:12px 0}
h1,h2,p{margin:.4em 0}h1{font-size:clamp(26px,4.5vw,44px);line-height:1.08;letter-spacing:-.03em}
h2{font-size:21px}header{padding:12px 6px 20px}small,.muted,footer{color:#516374;font-size:14px}
header small{color:#00695e;font-weight:700;letter-spacing:.1em}
label{cursor:pointer;background:white;border:1px solid #b3c0cc;border-radius:6px;display:inline-block;padding:8px 10px;margin:3px 3px 3px 0;font-size:14px}
input{position:absolute;opacity:0}input:checked+label{color:white;background:#153f52}input:focus-visible+label{outline:3px solid #df6900}
section{display:none}.line{display:grid;align-items:center;gap:12px;grid-template-columns:95px auto 94px;font-size:14px;font-variant-numeric:tabular-nums;margin:7px 0}
.track{height:15px;background:#eef2f5;border-radius:3px}.track i{display:block;height:100%;border-radius:3px}
.line span:last-child{text-align:right}table{width:100%;border-collapse:collapse;font-size:14px;font-variant-numeric:tabular-nums}td,th{border-bottom:1px solid #dee4e9;padding:7px 3px;text-align:left}
.plus{color:#006255}.minus{color:#964414}b{font-weight:680}.wrap{overflow:auto}td{white-space:nowrap}
.cards{display:grid;grid-template-columns:1fr 1fr;gap:16px;margin:16px 0}article{padding:14px;border:1px solid #d8dee3;border-radius:8px}
article .line{grid-template-columns:48px auto 73px;gap:7px}footer{padding:8px}
@media(max-width:700px){.cards{grid-template-columns:1fr}}
@media print{section{display:block;break-inside:avoid}label{display:none}*{print-color-adjust:exact}}
"""
for i in range(len(cases)):
    style+=f'#p{i}:checked ~ #case{i}{{display:block}}'
html = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>When does screening save GPU work?</title><style>',style,'</style><main>',"""
<header><small>ATG RESEARCH &nbsp; / &nbsp; GPU CALIBRATION &nbsp; / &nbsp; 17 DEC 2026</small>
<h1>When does screening save GPU work?</h1>
<p>On the larger tight panel, one proof removed four of nine GPU profiles. Both schedules kept the same five widths. The experiment measures the cost of building a timing table for synthetic tiles. It gives no estimate of neural inference speed.</p>
</header>
<p class="muted">Choose a panel. The number is n, with 2ⁿ labels per field. Tight allows relative error 1/1024, loose allows 1/128, and shared serves both with one timing table.</p>"""]
def bar(label,value,top,color,text):
    assert 0<=value<=top
    return f'<div class="line"><span>{label}</span><div class="track"><i style="background:{color};width:{value/top*100:.3f}%"></i></div><span>{text}</span></div>'

for i,(n,p) in enumerate(cases):
    checked = 'checked' if not i else ''
    html.append(f'<input type="radio" name="panel" id="p{i}" {checked}><label for="p{i}">{labels[p]} · {n}</label>')
for i,(n,p) in enumerate(cases):
    c=counts[n,p]
    panel=[r for r in rows if r['n']==n and r['panel']==p]
    assert len(panel)==12
    html.append(f"""<section id="case{i}"><small>{labels[p].upper()} &nbsp; / &nbsp; n = {n} &nbsp; / &nbsp; d = {1<<int(n):,}</small>
    <h2>{c['widths_F']} profiles before screening → {c['widths_S']} after screening</h2>""")
    if c['widths_F']==c['widths_S']:
        html.append('<p>Every width still has a surviving request. No GPU profiles are saved.</p>')
    else:
        html.append(f"<p>The new bound excludes {c['added']} additional candidate splits. The distinct widths determine GPU work.</p>")
    html.append('<div class="cards">')
    for r in panel:
        if r['hot']!='0' or r['contrast']!='late/early':continue
        a,b=float(r['reference_ms']),float(r['early_ms'])
        html.append(f"<article><b>Seed {r['seed']} · empty timing table</b>")
        for name,x,color in [('Late',a,'#637b92'),('Early',b,'#008071')]:
            html.append(bar(name,x,19 if n=='21' else 3.5,color,f'{x:.3f} ms'))
        html.append('</article>')
    html.append("""</div><p class="muted">Median wall times. Early checks the width cutoff before profiling. Late applies the same cutoff after profiling. Each bar starts at zero.</p>
    <h2>Paired ratios and 95% intervals</h2>
    <p class="muted">Reference time divided by early time. Above 1 favors early screening. Rank uses conventional tests. Prior adds the earlier geometric test. Only late guarantees the same final set as early by construction.</p>
    <div class="wrap"><table><thead><tr><th>Timing table</th><th>Reference</th><th>Seed 18337</th><th>Seed 41047</th></tr></thead><tbody>""")
    for hot,cache in [('0','Empty'),('1','Full')]:
        for method,reference in [('late','Late'),('rank','Rank'),('previous','Prior')]:
            html.append(f'<tr><td>{cache}</td><td>{reference}</td>')
            for seed in ('18337','41047'):
                r, = [r for r in panel if r['seed']==seed and r['hot']==hot and r['contrast']==method+'/early']
                ratio,lo,hi=[float(r[x]) for x in ('ratio','lo','hi')]
                css='plus' if lo>1 else ('minus' if hi<1 else '')
                html.append(f'<td class="{css}"><b>{ratio:.3f}</b> [{lo:.3f}, {hi:.3f}]</td>')
            html.append('</tr>')
    html.append('</tbody></table></div><p class="muted">A full timing table triggers no GPU jobs. Any remaining cost is host work. The ratio is the median across 21 paired trials, so it can differ from the ratio of the two bars.</p></section>')
html.append("""<aside><h2>How the error budget changes the result</h2>
<p>Additional candidate exclusions over prior tests across 4,752 settings at each tolerance. Tighter budgets allow fewer nonzero corrections. The grid was chosen to investigate that effect.</p>""")
for e in sorted(errors,key=lambda x:int(x.split('/')[1])):
    val=errors[e]['added']
    html.append(bar(e,val,1000,'#275c84',f'{val:,}'))
html.append("""<p class="muted">The original 2,448 settings yielded zero additional exclusions. These exploratory counts include multiple settings with the same width. They cannot be read as percentages of latency saved.</p></aside>
<footer>RTX 4060 Laptop GPU · INT8 inputs · 32 × 8 output tile · 3 warm-ups · 4,000 paired bootstrap resamples. The range experiment followed the initial per-proposal comparison. Intervals describe one device and omit multiplicity adjustment. See README.md and THEORY.md for assumptions and the complete protocol.</footer></main></html>""")
(here/'report.html').write_text(''.join(html),encoding='utf8',newline='\n')
