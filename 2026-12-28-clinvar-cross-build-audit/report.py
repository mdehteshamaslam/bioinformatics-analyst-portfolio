"""Rebuild publication-style PNG and self-contained interactive HTML from aggregate CSV."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
m=pd.read_csv(ROOT/'metrics.csv')
g=pd.read_csv(ROOT/'strata.csv')
p=m[(m.direction=='37->38')&(m.stratum=='All')]
labels=['RS only (all)','RS only (unique)','RS + allele (unique)']
colors=['#d97706','#64748b','#007f86']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
 'axes.spines.right':False,'axes.titleweight':'bold','axes.labelcolor':'#1e293b','text.color':'#172d43',
 'axes.edgecolor':'#aab7c5','xtick.color':'#334155','ytick.color':'#334155','axes.grid':True,'grid.alpha':.22,'axes.axisbelow':True})
fig,axs=plt.subplots(1,2,figsize=(11.8,4.8),layout='constrained')
for i,(ax,col,title,xlab) in enumerate(zip(axs,['correct_pct','discordant_pct'],['Database identity recovered','Wrong identity + discordant label'],['% of matched reference cohort','% of matched reference cohort'])):
 vals=p[col].to_numpy()
 bars=ax.barh(labels,vals,color=colors,height=.58)
 ax.invert_yaxis();ax.set_title(title,loc='left',pad=13);ax.set_xlabel(xlab);ax.grid(axis='y',visible=False)
 ax.set_xlim(0,max(vals)*1.22)
 for bar,v,n in zip(bars,vals,p['correct' if i==0 else 'discordant']):
    ax.text(v+max(vals)*.018,bar.get_y()+bar.get_height()/2,f'{v:.2f}%\n({int(n):,})',va='center',fontsize=10)
fig.get_layout_engine().set(rect=(0,.075,1,.925))
fig.suptitle('Cross-build linkage benchmark | ClinVar 2026-12-15',fontsize=15,fontweight='bold',x=.05,ha='left')
fig.text(.05,.005,'GRCh37 → GRCh38 | 4,024,530 eligible source variants. Zero discordant labels ≠ zero wrong identities; guarded rule returned 2 wrong identities.',fontsize=8,color='#46566a')
fig.savefig(ROOT/'benchmark.png',dpi=155,bbox_inches='tight',pad_inches=.19)
plt.close(fig)
s=m[(m.direction=='37->38')&(m.method=='naive_rs')].set_index('stratum')
rows=['All','RS-bearing','high review','chr1–12','chr13–22','SNV','INDEL','MNV','class B','class P','class U']
x=s.loc[rows,'discordant_pct'];n=s.loc[rows,'discordant'];den=s.loc[rows,'n']
fig,ax=plt.subplots(figsize=(9.4,6.9),layout='constrained')
ax.barh(rows,x,color=['#d97706']+['#147783']*(len(rows)-1),height=.62)
ax.invert_yaxis();ax.set_xlim(0,max(x)*1.63)
for y,(v,num,tot) in enumerate(zip(x,n,den)):
 ax.text(v+.08,y,f'{v:.2f}%  ({num:,}/{tot:,})',va='center',fontsize=9)
ax.set_title('Naïve rsID joins: discordant-label exposure by prespecified stratum',loc='left',pad=14)
ax.set_xlabel('% of eligible source records in stratum (overlapping strata; not additive)')
ax.grid(axis='y',visible=False)
fig.savefig(ROOT/'strata.png',dpi=155,bbox_inches='tight',pad_inches=.16)
plt.close(fig)

# No external JS/CSS or raw variants; metrics only.
payload=m.to_json(orient='records').replace('</','<\\/')
template='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ClinVar cross-build audit</title><style>
:root{color-scheme:light;--ink:#172d43;--muted:#516479;--teal:#007f86;--amber:#d97706;--line:#d6e1e8}
*{box-sizing:border-box}body{margin:0;font:16px/1.5 system-ui,sans-serif;background:#f2f6f8;color:var(--ink)}
main{max-width:1050px;margin:auto;padding:30px 18px}h1{font-size:clamp(26px,4vw,42px);line-height:1.14;margin:8px 0 12px}h2{font-size:20px;margin:0 0 12px}p{margin:8px 0}small{color:var(--muted)}
section{padding:22px;margin:16px 0;background:white;border:1px solid var(--line);border-radius:14px}.over{font-size:12px;color:var(--teal);letter-spacing:.12em;text-transform:uppercase;font-weight:700}
.controls{display:flex;gap:14px;flex-wrap:wrap}label{font-weight:650;display:grid;gap:5px;flex:1;min-width:180px}select{font:inherit;padding:9px;background:white;border:1px solid #a8b8c3;border-radius:6px;color:var(--ink)}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px;margin-top:18px}.kpis div{background:#edf5f6;padding:14px;border-radius:9px}.kpis strong{display:block;font-size:26px;font-variant-numeric:tabular-nums}
.legend{font-size:13px;color:var(--muted)}.bar{height:13px;background:#e5edf0;border-radius:6px;overflow:hidden}.fill{height:100%;border-radius:6px}.barlabel{display:flex;justify-content:space-between;gap:8px;margin:12px 0 4px;font-size:14px}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:14px}th,td{padding:10px;text-align:right;border-bottom:1px solid var(--line)}th:first-child,td:first-child{text-align:left}.scroll{overflow:auto}.notice{border-left:4px solid var(--amber);padding:10px 12px;background:#fff8eb;color:#6d4b18}footer{color:var(--muted);font-size:13px}
</style></head><body><main>
<p class="over">Research portfolio / methodological benchmark</p><h1>Can variant identifier joins transfer the wrong classification?</h1>
<p>NCBI ClinVar, archived release 15 Dec 2026 · matched GRCh37 and GRCh38 variants · Mohd Ehtesham portfolio</p>
<section><h2>Explore the benchmark</h2><div class="controls"><label>Direction<select id="direction"><option value="37->38">GRCh37 → GRCh38</option><option value="38->37">GRCh38 → GRCh37</option></select></label><label>Source stratum<select id="stratum"></select></label></div><div id="kpis" class="kpis" aria-live="polite"></div></section>
<section><h2>Correct identity recovery</h2><div id="recover"></div><h2 style="margin-top:22px">Discordant classification exposure</h2><div id="risk"></div><p class="legend">Percent of all eligible source records in selected stratum. The two charts share a 0–100% denominator but the exposure chart rescales its bar length within the selected stratum; numeric labels report the true percentages.</p></section>
<section><h2>Counts by matching policy</h2><div class="scroll"><table><thead><tr><th>Policy</th><th>Returned</th><th>Correct</th><th>Wrong identity</th><th>Different label</th><th>Opposite B/P</th><th>Abstained</th></tr></thead><tbody id="rows"></tbody></table></div><p class="notice">Naïve joins may return both correct and wrong candidates for the same record. A different label is a database-linkage outcome, not evidence of a diagnostic error. No patient or clinical decision data are used.</p></section>
<footer>Source: NCBI ClinVar. Data attribution and limitations in README.md. This is a same-release benchmark, not independent clinical validation or clinical advice.</footer>
</main><script>
const data=__DATA__;
const labs={naive_rs:"RS only (all)",unique_rs:"RS only (unique)",unique_rs_alleles:"RS + chr + REF/ALT (unique)"};
const color={naive_rs:"#d97706",unique_rs:"#64748b",unique_rs_alleles:"#007f86"};
const d=document.getElementById("direction"),s=document.getElementById("stratum");
const format=new Intl.NumberFormat("en-US"), pct=v=>Number(v).toFixed(3)+"%";
[...new Set(data.map(x=>x.stratum))].forEach(x=>{const o=document.createElement("option");o.value=x;o.textContent=x;s.appendChild(o)});
function mark(id,rs,k,max){document.getElementById(id).innerHTML=rs.map(r=>`<div class="barlabel"><span>${labs[r.method]}</span><b>${pct(r[k+"_pct"])} · ${format.format(r[k])}</b></div><div class="bar"><div class="fill" style="width:${max?100*r[k+"_pct"]/max:0}%;background:${color[r.method]}"></div></div>`).join("")}
function render(){const rs=data.filter(x=>x.direction===d.value&&x.stratum===s.value),a=rs[0],c=rs[2];
document.getElementById("kpis").innerHTML=`<div>Reference variants<strong>${format.format(a.n)}</strong></div><div>Naïve discordant exposure<strong>${pct(a.discordant_pct)}</strong></div><div>Guarded identity recovery<strong>${pct(c.correct_pct)}</strong></div>`;
mark("recover",rs,"correct",100);mark("risk",rs,"discordant",Math.max(...rs.map(r=>r.discordant_pct)));
document.getElementById("rows").innerHTML=rs.map(r=>`<tr><td>${labs[r.method]}</td>${["returned","correct","wrong","discordant","opposite","abstain"].map(k=>`<td>${format.format(r[k])}</td>`).join("")}</tr>`).join("");}
d.addEventListener("change",render);s.addEventListener("change",render);render();
</script></body></html>'''
(ROOT/'report.html').write_text(template.replace('__DATA__',payload),encoding='utf-8')
print('Created benchmark.png, strata.png, report.html.')
