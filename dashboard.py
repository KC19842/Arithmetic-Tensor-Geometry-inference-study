"""Render the repeated-inference dashboard offline. Usage: python dashboard.py [results_dir]"""
import argparse
import csv
import json
import math
from pathlib import Path


def read_table(folder, filename, labels, metrics):
    keys = ["model", "batch", "workload", labels]
    fields = metrics.split()
    rows, seen = [], set()
    with (folder / filename).open(encoding="utf-8-sig", newline="") as f:
        table = csv.DictReader(f)
        missing = set(keys + fields).difference(table.fieldnames or ())
        if missing:
            raise ValueError(f"{filename} missing {sorted(missing)}")
        for row in table:
            key = tuple(row[name] for name in keys)
            if key in seen:
                raise ValueError(f"Duplicate {filename} row {key}")
            seen.add(key)
            values = {name: row[name] for name in keys}
            values["batch"] = int(row["batch"])
            for name in fields:
                n = float(row[name]) if row[name].strip() else None
                if n is not None and not math.isfinite(n):
                    raise ValueError(f"Nonfinite {name} at {key}")
                values[name] = n
            rows.append(values)
    if not rows:
        raise ValueError(f"No records in {filename}")
    return rows


def load_run(folder, source, suffix):
    records = read_table(folder, f"summary{suffix}.csv", "arm",
                         "ms lo hi ips hit_rate setup_ms amortized_ms accuracy changed "
                         "relative_l2 kl_nats geo read_bytes write_bytes peak_bytes flops operators")
    pairs = read_table(folder, f"comparisons{suffix}.csv", "contrast", "ratio lo hi amortized_ratio")
    run = source / "run.json"
    meta = json.loads(run.read_text(encoding="utf-8")) if run.exists() else {}
    plan_file = source / "plans.json"
    plans = json.loads(plan_file.read_text(encoding="utf-8")) if plan_file.exists() else []
    strategies = {f"{p['model']}-{p['batch']}": p["strategies"] for p in plans}
    return dict(rows=records, pairs=pairs, plans=strategies,
                run={key: meta.get(key) for key in ("device", "rounds", "requests", "warmup", "seed")})


def render(folder):
    files = {"trials.csv": "Timed trials", "quality_and_memory.json": "Quality and memory",
             "run.json": "Run settings", "plans.json": "Execution plans", "order_scan.json": "Order scan",
             "math.json": "Math checks", "arithmetic_ablation.csv": "Arithmetic ablation",
             "traffic_probe.json": "Counter probe", "setup.csv": "Setup costs",
             "scaling.csv": "Amortization", "prediction.csv": "Order prediction"}
    payload = []
    for name, suffix in [("primary", ""), ("repeat", "_repeat")]:
        if suffix and not (folder / f"summary{suffix}.csv").exists():
            continue
        source = folder / name
        if not source.is_dir():
            source = folder
        item = load_run(folder, source, suffix)
        item["files"] = {f"summary{suffix}.csv": "Arm summaries",
                         f"comparisons{suffix}.csv": "Paired comparisons"}
        for name, label in files.items():
            for path in (source / name, folder / name):
                if path.exists():
                    item["files"][path.relative_to(folder).as_posix()] = label
                    break
        payload.append(item)
    data = json.dumps(payload, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c")
    return PAGE.replace("__STUDY_DATA__", data)


PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Repeated inference · Arithmetic tensor geometry</title>
<style>
:root{--paper:#f4f6f5;--ink:#152c39;--sub:#506470;--line:#d8e1e0;--a:#9a4617;--b:#006c63;--mint:#e4f3ee;--sand:#fff0e3}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:15px/1.55 system-ui,"Segoe UI",sans-serif;font-variant-numeric:tabular-nums}
main,header>div{max-width:1280px;padding:0 clamp(15px,4vw,50px);margin:auto}
header{background:#102d38;color:white;padding:26px 0 48px;border-top:4px solid #50ceab}
.eyebrow,label,th{font-size:12px;letter-spacing:.055em;font-weight:650;text-transform:uppercase}
.eyebrow{color:#86e2c6;letter-spacing:.14em}
h1,h2,h3,p{margin:0}
h1{font-size:clamp(31px,4vw,46px);line-height:1.2;letter-spacing:-.035em;margin:5px 0 6px;font-weight:650}
h2{font-size:21px;line-height:1.25;letter-spacing:-.02em}
h3{font-size:16px}
header p{color:#c8dadf;font-size:14px}
main{margin-top:-24px;padding-bottom:32px}
.panel{background:white;border:1px solid var(--line);border-radius:13px;padding:clamp(14px,2vw,22px);margin-bottom:16px}
.filters{display:grid;grid-template-columns:1.3fr 1.2fr .65fr .97fr .78fr;gap:15px}
label{color:var(--sub);min-width:0}
select{font:600 15px system-ui;color:var(--ink);background:white;border:1px solid #b0c1c6;border-radius:7px;padding:10px;width:100%;margin-top:5px}
:focus-visible{outline:3px solid #1480bb;outline-offset:2px}
.hint,figcaption{font-size:14px;color:var(--sub);margin-top:6px}
.filters+p{border-top:1px solid var(--line);padding-top:12px;margin-top:14px}
.lead,.section{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:12px}
.lead{display:grid;grid-template-columns:minmax(240px,1.25fr) 1fr 1fr;align-items:stretch;gap:13px}
.lead>div{padding:15px 18px;background:white;border-radius:12px;border:1px solid var(--line)}
.lead .numerator{background:var(--sand);border-color:#efd5c0;color:var(--a)}
.lead .denominator{background:var(--mint);border-color:#c0e3d8;color:var(--b)}
.big{font-size:clamp(22px,2.5vw,32px);line-height:1.3;font-weight:660;letter-spacing:-.035em;display:block;margin:4px 0}
.lead p{font-size:14px}
.charts{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:20px;margin-top:18px}
.charts figure{margin:0;min-width:0;container-type:inline-size}
svg{width:100%;display:block;overflow:visible}
svg text{font:13px system-ui;fill:var(--sub)}
svg .selected{fill:var(--ink);font-weight:bold}
@container(max-width:400px){svg text{font-size:17px}}
.scroll-help{display:none}
.scroll{display:block;margin:16px -2px 0;overflow:auto}
table{border-collapse:collapse;white-space:nowrap;font-size:14px;width:100%;text-align:right}
th,td{padding:10px 11px;border-bottom:1px solid #e4ebea}
th{font-size:11px;color:var(--sub);letter-spacing:.04em;background:#f2f6f5}
tbody tr{background:white}
th:first-child,td:first-child{text-align:left;position:sticky;left:0;box-shadow:1px 0 #e4ebea}
th:has(.left){text-align:left}
td:first-child{background:inherit;font-weight:650}
tbody tr.numerator{background:var(--sand)}
tbody tr.denominator{background:var(--mint)}
tbody tr:hover{background:#edf2fb}
.left{text-align:left}
button{font:inherit;border:0;background:transparent;padding:0;cursor:pointer;color:var(--b);text-decoration:underline;text-underline-offset:3px}
.section label{display:flex;align-items:center;gap:10px}
.section select{margin:0;width:auto}
.source{border-top:1px solid var(--line);padding-top:20px}
.source div{display:flex;flex-wrap:wrap;gap:7px 20px;margin:12px 0}
a{color:var(--b);font-weight:600;text-underline-offset:3px}
.a{color:var(--a)}.b{color:var(--b)}
.section strong{margin-left:12px}
@media(max-width:985px){.filters{grid-template-columns:repeat(2,minmax(0,1fr))}.filters label:last-child{grid-column:span 2}.lead{grid-template-columns:repeat(2,minmax(0,1fr))}.lead>div:first-child{grid-column:span 2}.scroll-help{display:block;font-size:13px;color:var(--sub);margin-top:7px}}
@media(max-width:730px){.charts{grid-template-columns:1fr}.lead>div{padding:11px}.lead{gap:8px}.lead p{font-size:13px}.section label{flex-wrap:wrap}.filters{gap:10px}select{font-size:14px;padding:9px 4px}.big{font-size:21px}}
@media(max-width:490px){.filters label:nth-child(-n+2){grid-column:span 2}.lead{grid-template-columns:1fr}.lead>div:first-child{grid-column:auto}.section strong{margin-left:0;margin-right:12px}}
@media(max-width:650px){#table :is(th,td):nth-child(2),#comparisons :is(th,td):nth-child(2),#comparisons :is(th,td):nth-child(3){display:none}th,td{padding:10px 7px}#table td:first-child{white-space:normal;max-width:120px}#table td:first-child::after{content:attr(data-label);display:block;line-height:1.2;font-size:12px;font-weight:400;color:var(--sub)}}
@media print{body{background:white}header{background:white;color:var(--ink)}header p,.eyebrow{color:var(--sub)}.panel{break-inside:avoid}.scroll{overflow:visible}th,td{padding:4px}table{font-size:10px}}
</style>
</head>
<body>
<header><div>
<div class="eyebrow">Arithmetic tensor geometry</div>
<h1>Repeated inference</h1>
<p id="metadata"></p>
</div></header>
<main>
<section class="panel" aria-label="Study selection">
<div class="filters">
<label>Model<select id="model"></select></label>
<label>Workload<select id="workload"></select></label>
<label>Batch size<select id="batch"></select></label>
<label>Latency ratio<select id="contrast"></select></label>
<label>Run seed<select id="seed"></select></label>
</div>
<p id="context" class="hint"></p>
</section>
<section class="lead" id="cards" aria-live="polite" aria-label="Selected comparison"></section>
<p class="hint" id="interpret" style="margin:9px 2px 18px"></p>
<section class="panel">
<div class="section"><h2>Scaling by batch size</h2><div id="legend"></div></div>
<div class="charts">
<figure><h3>Latency · ms per batch</h3><div id="latency"></div></figure>
<figure><h3>Throughput · images per second</h3><div id="speed"></div></figure>
</div>
<p class="hint">Points show the measured batch sizes at equal spacing. Latency whiskers show 95% bootstrap intervals. The shaded column marks the selected batch. Coincident markers can overlap.</p>
</section>
<section class="panel">
<div class="section"><h2>Execution arms</h2>
<label>View<select id="view"><option value="time">Latency and reuse</option><option value="planning">Planning and paths</option><option value="quality">Output quality</option><option value="work">Operations and memory</option></select></label></div>
<p class="hint" id="detail"></p>
<p class="scroll-help">Scroll tables sideways to see all columns.</p>
<div class="scroll" id="table" tabindex="0" role="region" aria-label="Arm measurements"></div>
</section>
<section class="panel">
<h2>Paired comparisons</h2>
<p class="hint">Select a ratio to update the charts. Each estimate is the median of within-round latency ratios. It can differ from dividing two medians. The last column includes amortized setup. Intervals describe timing variation across rounds for this fixed stream, without adjustment for multiple comparisons.</p>
<div class="scroll" id="comparisons" tabindex="0" role="region" aria-label="Latency ratios"></div>
<div id="interactionPanel">
<h3 style="margin-top:18px">Descriptive interactions</h3>
<p class="hint">These ratios compare each contrast with A/C within the same round. A value of one indicates equal relative effects. The B/D contrast also changes the order selector where empirical tuning applies.</p>
<div class="scroll" id="interactions" tabindex="0" role="region" aria-label="Interaction estimates"></div>
</div>
</section>
<footer class="source">
<h2>Data and checks</h2><div id="links"></div>
<p class="hint">This page embeds the summaries. Links open companion files for the selected run. The study treats each request as a separate inference and assumes no tensor-power equivalence. The floating-point classifiers lack a verified modular representation, so the arithmetic gate cannot exclude a neural plan. Arithmetic tests use separate synthetic inputs.</p>
</footer>
</main>
<script>
"use strict";
const runs=__STUDY_DATA__;
const $=id=>document.getElementById(id);
const escapeText=value=>String(value).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;').replaceAll("'","&#39;");
const unique=items=>[...new Set(items)];
const fmt=(n,d=3)=>n==null?'—':n.toLocaleString('en-US',{minimumFractionDigits:d,maximumFractionDigits:d});
const pct=n=>n==null?'—':fmt(n*100,2)+'%';
const sci=n=>n==null?'—':n===0?'0':n.toExponential(2);
const int=n=>fmt(n,0);
const interval=r=>fmt(r.lo)+' – '+fmt(r.hi);
const descriptions={
 A:'Original eager model',B:'Conventional optimization',C:'Geometric rule and arithmetic check',
 D:'Combined configuration',E:'Matched size heuristic','D-G':'D with native order',
 'D-R':'D without arithmetic check',M:'Fewest multiply-accumulates',P:'Alternative site placement',
 LRU:'Exact response cache only',Graph:'Graph replay only','D-cache':'D without response cache'
};
const models={conv:'Convolutional network',mlp:'Multilayer perceptron',modes:'Four-mode classifier'};
const streams={identical:'Identical batches',overlap:'Partial overlap',semantic:'Same label pattern',random:'Independent draws',adversarial:'Adversarial to reuse'};
const notes={
 identical:'Every request repeats the first batch.',
 overlap:'Each consecutive pair repeats one whole batch.',
 semantic:'Each request repeats the class sequence with different handwriting.',
 random:'Images are sampled independently with replacement.',
 adversarial:'Distinct examples receive pixel noise of up to one intensity level.'
};
const order=Object.keys(descriptions);
function select(id,items,preferred,names={}){
 const node=$(id);
 node.innerHTML=items.map(v=>'<option value="'+escapeText(v)+'">'+escapeText(names[v]||v)+'</option>').join('');
 node.value=String(items.find(v=>String(v)===String(preferred))??items[0]);
}
function drawChart(id,rows,batches,arms,metric){
 const w=516,h=241,x0=101,x1=477,y0=20,y1=198;
 const x=i=>batches.length===1?(x1+x0)/2:x0+i*(x1-x0)/(batches.length-1);
 const set=arms.map(a=>batches.map(b=>rows.find(r=>r.arm===a&&r.batch===b)));
 const high=Math.max(0,...set.flat().filter(Boolean).map(r=>Math.max(r[metric],metric==='ms'?r.hi:0)));
 const step=Math.pow(10,Math.floor(Math.log10(high||1))-1);
 const max=Math.ceil((high||1)/step)*step;
 const y=n=>y1-(y1-y0)*n/max;
 const decimals=metric==='ms'?Math.max(1,Math.ceil(-Math.log10(max/4))+1):0;
 let svg='<svg viewBox="0 0 '+w+' '+h+'" role="img" aria-label="'+(metric==='ms'?'Latency':'Throughput')+' across batch sizes">';
 svg+='<rect width="52" x="'+(x(batches.indexOf(+$('batch').value))-26)+'" y="8" height="222" rx="6" fill="#f0f4f5"/>';
 for(let i=0;i<=4;i++){
   const n=max*i/4;
   svg+='<path d="M86 '+y(n)+' H496" stroke="#d9e2e2"/><text x="78" y="'+(y(n)+4)+'" text-anchor="end">'+fmt(n,decimals)+'</text>';
 }
 batches.forEach((b,i)=>{svg+='<text x="'+x(i)+'" y="221" text-anchor="middle" class="'+(b===+$('batch').value?'selected':'')+'">'+b+'</text>';});
 set.forEach((series,s)=>{
   const color=s?'#006c63':'#9a4617';
   const points=series.map((r,i)=>r?x(i)+','+y(r[metric]):null);
   svg+='<g stroke="'+color+'" stroke-width="2.3" fill="none">';
   for(let i=1;i<series.length;i++){
     if(points[i-1]&&points[i])svg+='<path d="M'+points[i-1]+' L'+points[i]+'" '+(s?'stroke-dasharray="7 4"':'')+'/>';
   }
   series.forEach((r,i)=>{
     if(!r)return;
     const cx=x(i),cy=y(r[metric]);
     const label=escapeText(r.arm)+' · batch '+r.batch+' · '+(metric==='ms'?fmt(r.ms)+' ms ('+interval(r)+')':int(r.ips)+' images/s');
     svg+='<g><title>'+label+'</title>';
     if(metric==='ms'){
       const t=y(r.hi),b=y(r.lo),u=cx+(s?3:-3);
       svg+='<path stroke-width="1.6" d="M'+u+' '+t+' V'+b+' M'+(u-4)+' '+t+' h8 M'+(u-4)+' '+b+' h8"/>';
     }
     svg+=s?'<path fill="'+color+'" d="M'+cx+' '+(cy-5)+' l5 5 -5 5 -5 -5 Z"/>':'<circle fill="white" r="7" cx="'+cx+'" cy="'+cy+'"/>';
     svg+='</g>';
   });
   svg+='</g>';
 });
 $(id).innerHTML=svg+'</svg>';
}
function table(headers,body){
 return '<table><thead><tr>'+headers.map(h=>'<th scope="col">'+h+'</th>').join('')+'</tr></thead><tbody>'+body.join('')+'</tbody></table>';
}
function displayArms(rows,a,b,plans,requests){
 const view=$('view').value;
 const settings={
   time:[['Median ms','95% interval','Images/s','Hit rate','Setup ms','Amortized ms'],
     r=>[fmt(r.ms),interval(r),int(r.ips),pct(r.hit_rate),fmt(r.setup_ms),fmt(r.amortized_ms)],
     'Each timed stream starts with an empty response cache. Latency is the median of stream times divided by request count. Amortized latency charges setup over '+requests+' requests.'],
   planning:[['Execution path','Cache slots','Selector µs','Gate µs','ATG µs','Wire score'],
     r=>{
       const s=plans[r.arm];
       const us=ms=>ms==null?'—':fmt(ms*1000,1);
       return [escapeText(s?.key||'—'),int(s?.capacity),us(s?.selector_ms),us(s?.gate_ms),us(s?.atg_planning_ms),fmt(r.geo)];
     },
     'A path records contraction order, fusion and replay. The ATG column includes the geometric selector and eligibility check where enabled. Empirical order search appears in total setup. P uses axis placement, other scored plans use a line.'],
   quality:[['Accuracy','Changed labels','Relative L2','KL (nats)'],
     r=>[pct(r.accuracy),int(r.changed),sci(r.relative_l2),sci(r.kl_nats)],
     'Accuracy uses the test labels. Changes in predicted class, relative logit error and mean KL divergence use the original eager model as reference. Repeated images count each time.'],
   work:[['FLOPs','Operators','Reads (B)','Writes (B)','Peak Δ (B)','Wire score'],
     r=>[fmt(r.flops,1),fmt(r.operators,2),fmt(r.read_bytes,1),fmt(r.write_bytes,1),int(r.peak_bytes),fmt(r.geo,3)],
     'FLOPs, operators and logical tensor bytes are estimates per request, including cache hits. Physical DRAM traffic was unavailable. Peak Δ measures extra allocated GPU memory during a stream above the prepared state. The geometric score has no calibrated conversion to bytes or time.']
 };
 const [headers,cells,note]=settings[view];
 $('detail').textContent=note;
 $('table').innerHTML=table(['Arm','<span class="left">Policy</span>',...headers],rows.map(r=>
   '<tr class="'+(r.arm===a?'numerator':r.arm===b?'denominator':'')+'"><td data-label="'+escapeText(descriptions[r.arm])+'">'+escapeText(r.arm)+'</td><td class="left">'+(descriptions[r.arm]||'')+'</td>'+cells(r).map(c=>'<td>'+c+'</td>').join('')+'</tr>'));
}
function update(){
 const data=runs[+$('seed').value];
 const run=data.run;
 const requests=run.requests || 16;
 $('metadata').textContent=[run.device,'FP32',run.rounds && run.rounds+' timed rounds',requests+' requests per stream',run.warmup && run.warmup+' warm-up streams'].filter(Boolean).join('  ·  ');
 $('links').innerHTML=Object.entries(data.files).map(([href,name])=>'<a href="'+href+'">'+name+'</a>').join('');
 select('model',unique(data.rows.map(r=>r.model)),$('model').value||'modes',models);
 const model=$('model').value;
 const subset=data.rows.filter(r=>r.model===model);
 select('workload',unique(subset.map(r=>r.workload)),$('workload').value||'random',streams);
 const workload=$('workload').value;
 const rows=subset.filter(r=>r.workload===workload);
 const batches=unique(rows.map(r=>r.batch)).sort((x,y)=>x-y);
 select('batch',batches,$('batch').value||16);
 const batch=+$('batch').value;
 const current=rows.filter(r=>r.batch===batch).sort((x,y)=>order.indexOf(x.arm)-order.indexOf(y.arm));
 const selected=data.pairs.filter(r=>r.model===model&&r.workload===workload&&r.batch===batch);
 const pairs=selected.filter(r=>r.contrast.includes('/'));
 const interactions=selected.filter(r=>r.contrast.startsWith('interaction_'));
 select('contrast',pairs.map(r=>r.contrast),$('contrast').value||'E/D');
 const pair=pairs.find(p=>p.contrast===$('contrast').value);
 const [a,b]=pair.contrast.split('/');
 const plans=data.plans[model+'-'+batch]||{};
 const same=plans[a]&&plans[b]&&plans[a].key===plans[b].key&&plans[a].capacity===plans[b].capacity;
 const arms=[a,b];
 $('context').textContent=(notes[workload]||'')+' '+(model==='modes'?'The four-mode layer admits 24 contraction orders.':'This fixed-order model serves as a negative control for geometric planning.');
 $('cards').innerHTML='<div><h3>'+escapeText(a)+' / '+escapeText(b)+' · Median paired ratio</h3><span class="big">'+fmt(pair.ratio)+'×</span><p>95% paired interval &nbsp; '+interval(pair)+'</p></div>'+
   arms.map((arm,i)=>{
     const r=current.find(v=>v.arm===arm);
     return '<div class="'+(i?'denominator':'numerator')+'"><h3>'+(i?'◆ ':'○ ')+escapeText(arm)+' · '+descriptions[arm]+'</h3><span class="big">'+fmt(r.ms)+' ms</span><p>'+int(r.ips)+' images/s &nbsp; · &nbsp; '+pct(r.hit_rate)+' hits</p></div>';
   }).join('');
 $('interpret').textContent='Above 1 favors '+b+'. Below 1 favors '+a+'. '+(pair.lo<=1&&pair.hi>=1?'The interval includes equal latency. ':'')+
   (same?a+' and '+b+' share the same execution path and cache policy. A timing difference alone cannot identify an effect of geometry.':'A latency ratio describes the selected arms. It does not establish the cause of a difference.');
 $('legend').innerHTML='<strong class="a">○ '+escapeText(a)+' · solid</strong><strong class="b">◆ '+escapeText(b)+' · dashed</strong>';
 drawChart('latency',rows,batches,arms,'ms');
 drawChart('speed',rows,batches,arms,'ips');
 displayArms(current,a,b,plans,requests);
 const ratioCells=p=>'<td>'+fmt(p.ratio)+'×</td><td>'+interval(p)+'</td><td>'+fmt(p.amortized_ratio)+'×</td></tr>';
 const names=['Estimate','95% paired interval','Amortized'];
 $('comparisons').innerHTML=table(['Ratio','Numerator','Denominator',...names],pairs.map(p=>{
   const [x,y]=p.contrast.split('/');
   return '<tr class="'+(p===pair?'denominator':'')+'"><td><button type="button" data-ratio="'+escapeText(p.contrast)+'">'+escapeText(p.contrast)+'</button></td><td>'+descriptions[x]+'</td><td>'+descriptions[y]+'</td>'+ratioCells(p);
 }));
 $('interactionPanel').hidden=interactions.length===0;
 const formulas={interaction_B:'(B/D) ÷ (A/C)',interaction_native:'(D-G/D) ÷ (A/C)'};
 $('interactions').innerHTML=table(['Formula',...names],interactions.map(p=>
   '<tr><td>'+escapeText(formulas[p.contrast]||p.contrast)+'</td>'+ratioCells(p)));
}
select('seed',runs.map((_,i)=>i),0,runs.map(r=>r.run.seed??'—'));
for(const id of ['seed','model','batch','workload','contrast','view'])$(id).addEventListener('change',update);
$('comparisons').addEventListener('click',event=>{
 const v=event.target.dataset.ratio;
 if(v){$('contrast').value=v;update();$('contrast').focus();}
});
update();
</script>
</body>
</html>"""


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path)
    parser.add_argument("--results", "--out", type=Path)
    args = parser.parse_args()
    folder = args.results or args.folder or Path(__file__).resolve().parent / "results"
    destination = folder / "dashboard.html"
    destination.write_text(render(folder), encoding="utf-8")
    print(f"Wrote {destination}")
