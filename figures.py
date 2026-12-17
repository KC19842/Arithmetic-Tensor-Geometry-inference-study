"""Draw standalone SVG figures using recorded summaries. No graphics dependencies."""
import csv
from html import escape
from math import ceil,floor,log10
from pathlib import Path
import sys
ROOT=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'results'
INK='#142e40'
GRAY='#496370'
LINE='#dce6e8'
GREEN='#00766d'
BLUE='#414dbe'
ORANGE='#b24505'
def rows(name):
    with (ROOT/(name+'.csv')).open(encoding='utf8') as f: return list(csv.DictReader(f))

def draw(s): page.append(s)
def label(x,y,msg,size=16,color=INK,anchor='start',weight=400):
    draw(f'<text x="{x}" y="{y}" fill="{color}" font-weight="{weight}" font-size="{size}" text-anchor="{anchor}">{escape(str(msg))}</text>')
def line(x,y,X,Y,color=LINE,w=1,dash='none'):
    draw(f'<path d="M{x},{y} L{X},{Y}" stroke="{color}" stroke-width="{w}" stroke-dasharray="{dash}" fill="none"/>')
def dot(x,y,color,r=5):
    draw(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{color}" stroke="white" stroke-width="1.6"/>')
def start(title,description,height):
    page.clear()
    draw(f'<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="{height}" viewBox="0 0 1060 {height}" role="img" font-family="Segoe UI, Arial, sans-serif"><title>{escape(title)}</title><desc>{escape(description)}</desc><rect width="100%" height="100%" fill="#ffffff"/>')
    label(40,43,title,28,INK,weight=700)
    label(40,74,description,17,GRAY)
def save(name):
    draw('</svg>')
    (ROOT/name).write_text('\n'.join(page),encoding='utf8')

page=[]
start('Does the ordering rule add value as batches grow?',
      'Four-mode model  /  Five workloads per batch  /  Paired time ratios with 95% bootstrap intervals',590)
data={(r['run'],int(r['value'][6:]),r['contrast']):r for r in rows('aggregate')
      if r['group']=='model_batch' and r['value'].startswith('modes_')
      and r['contrast'] in ['D-G/D','D-G/E','E/D']}
lo=min(.85,floor(min(float(r['lo']) for r in data.values())*20)/20)
hi=max(1.25,ceil(max(float(r['hi']) for r in data.values())*20)/20)
for j,(text,c,color) in enumerate([('Default / geometry','D-G/D',GREEN),
                                   ('Default / size','D-G/E',BLUE),('Size / geometry','E/D',ORANGE)]):
    left=40+j*334
    label(left,124,text,20,color,weight=700)
    def px(v): return left+50+242*(float(v)-lo)/(hi-lo)
    for v in [lo,1,hi]:
        x=px(v)
        line(x,151,x,434,GRAY if v==1 else LINE,1.5,'4 4' if v==1 else 'none')
        label(x,465,f'{v:.2f}×',15,GRAY,'middle')
    for i,b in enumerate((1,16,64)):
        y=201+91*i
        label(left,y+5,b,17,INK,weight=600)
        for run,offset in [('primary',-12),('repeat',12)]:
            row=data[run,b,c]
            l,r,mid=map(px,[row['lo'],row['hi'],row['ratio']])
            h=y+offset
            line(l,h,r,h,color,2)
            for x in (l,r): line(x,h-4,x,h+4,color,2)
            if offset<0: dot(mid,h,color,6)
            else: draw(f'<rect x="{mid-5}" y="{h-5}" width="10" height="10" fill="white" stroke="{color}" stroke-width="2.5"/>')
dot(47,507,INK,6)
label(62,513,'Seed 43167',16)
draw(f'<rect x="188" y="502" width="10" height="10" fill="white" stroke="{INK}" stroke-width="2.5"/>')
label(209,513,'Seed 81493',16)
label(347,513,'Rows give batch size. Values above 1 favor the denominator.',16,GRAY)
label(40,556,'Geometry and minimum size share the same execution path. Their timing difference measures run-to-run variation.',17,INK,weight=600)
save('attribution.svg')

start('How long does setup matter?',
      'Four-mode model  /  Random inputs  /  Batch 16  /  Projected milliseconds per batch, logarithmic axis',592)
data=[r for r in rows('scaling') if r['model']=='modes' and r['workload']=='random'
      and r['batch']=='16' and r['arm'] in ['A','B','D','E']]
lo=floor(log10(min(float(r['amortized_ms']) for r in data)))
hi=ceil(log10(max(float(r['amortized_ms']) for r in data)))
for j,run in enumerate(['primary','repeat']):
    left=85+510*j
    label(left,122,['Seed 43167','Seed 81493'][j],18,INK,weight=600)
    def py(v): return 418-260*(log10(float(v))-lo)/(hi-lo)
    for ev in range(lo,hi+1):
        y=py(10**ev)
        label(left-16,y+5,f'{10**ev:g}',15,GRAY,'end')
        line(left,y,left+400,y)
    for i,b in enumerate([16,64,256,1024,4096]):
        label(left+100*i,449,b,15,GRAY,'middle')
    for arm,color in zip(['A','B','D','E'],[GRAY,ORANGE,GREEN,BLUE]):
        points=[(left+100*i,py(r['amortized_ms'])) for i,r in
                enumerate(r for r in data if r['run']==run and r['arm']==arm)]
        for a,b in zip(points,points[1:]): line(*a,*b,color,2.6,'6 4' if arm=='E' else 'none')
        for x,y in points: dot(x,y,color,4 if arm=='E' else 5)
label(530,481,'Batch requests per setup',16,GRAY,'middle')
for left,text,color in [(60,'A   Original',GRAY),(250,'B   Autotuned graph',ORANGE),(505,'D   Geometry',GREEN),(755,'E   Minimum size',BLUE)]:
    line(left,518,left+30,518,color,3,'6 4' if 'E ' in text else 'none')
    label(left+40,524,text,16,color,weight=600)
label(40,565,'Each projection adds one setup cost divided by the request count to the measured median. Cache resets every 16 batches.',16)
save('amortization.svg')
