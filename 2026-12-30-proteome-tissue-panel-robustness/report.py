"""Generate static figures and standalone offline filterable report."""
from pathlib import Path
import json,html
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
panels=pd.read_csv(ROOT/'panels.csv')
summary=pd.read_csv(ROOT/'summary.csv')
coverage=pd.read_csv(ROOT/'coverage.csv')
corr=pd.read_csv(ROOT/'atlas_concordance.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':'#223449','axes.labelcolor':'#33475b','axes.edgecolor':'#cbd5e1','axes.spines.top':False,'axes.spines.right':False,'xtick.color':'#475569','ytick.color':'#475569','axes.titleweight':'bold'})
teal='#087b83';blue='#3955a0';pale='#cad8e9';orange='#d98228'
fig,axs=plt.subplots(1,2,figsize=(13.8,5.5),gridspec_kw={'width_ratios':[1.3,1]})
fig.subplots_adjust(top=.77,bottom=.22,wspace=.35,left=.08,right=.98)
p=panels[panels['mode']=='primary']; a=p[p.panel=='GI removal'].set_index('target');b=p[p.panel=='control'].groupby('target')[['wang_new','hpa_new']].mean().reindex(a.index)
ys=np.arange(len(a));w=.17
for i,(values,label,color) in enumerate([(a.wang_new,'Wang: GI removal',teal),(b.wang_new,'Wang: control mean','#9bc8c8'),(a.hpa_new,'MannLab: GI removal',blue),(b.hpa_new,'MannLab: control mean',pale)]):
    bar=axs[0].bar(ys+(i-1.5)*w,values,w,color=color,label=label)
    for r,v in zip(bar,values):axs[0].text(r.get_x()+r.get_width()/2,v+.35,f'{v:.1f}' if i in (1,3) else f'{int(v)}',ha='center',va='bottom',fontsize=9)
axs[0].set_xticks(ys,[t.capitalize() for t in a.index]);axs[0].set_ylim(0,19);axs[0].set_ylabel('New gene-target calls');axs[0].set_title('Single-atlas new calls · 4-fold rule',loc='left')
axs[0].legend(loc='upper right',fontsize=8,frameon=False);axs[0].grid(axis='y',alpha=.18);axs[0].set_axisbelow(True)
modes=['primary','2-fold','8-fold','tissue median centered']; s=summary.set_index('mode').loc[modes]
x=np.arange(4)
for k,(v,l,c) in enumerate([(s.targeted_confirmed_count,'GI removal',teal),(s.mean_control_count,'Control mean',pale)]):
    bars=axs[1].bar(x+(k-.5)*.30,v,.30,color=c,label=l)
    for r,n in zip(bars,v):axs[1].text(r.get_x()+r.get_width()/2,n+.18,f'{n:.2f}'.rstrip('0').rstrip('.') if k else str(int(n)),ha='center',fontsize=9)
axs[1].set_xticks(x,['4-fold\nprimary','2-fold','8-fold','4-fold\ncentered']);axs[1].set_ylim(0,8);axs[1].set_ylabel('Confirmed new calls in both atlases');axs[1].set_title('Cross-atlas confirmation · sensitivity',loc='left');axs[1].legend(frameon=False,fontsize=9);axs[1].grid(axis='y',alpha=.18);axs[1].set_axisbelow(True)
fig.text(.08,.94,'Do missing GI comparators create reproducible tissue enrichment?',fontsize=17,weight='bold')
fig.text(.08,.875,'2,787 common complete genes × 3 fixed targets · 45 matched control pairs per target · no imputation',fontsize=11,color='#475569')
fig.text(.08,.06,'Primary outcome: 0 jointly confirmed new calls for GI omission and all controls. Seven at 2-fold is a sensitivity result, not confirmation of the primary hypothesis.',fontsize=10,color='#475569')
fig.savefig(ROOT/'primary.png',dpi=160,bbox_inches='tight',pad_inches=.18);plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(12.8,7.5),gridspec_kw={'width_ratios':[1.4,1]})
fig.subplots_adjust(top=.86,bottom=.18,wspace=.42,left=.18,right=.96)
y=np.arange(len(coverage))
axs[0].barh(y+.19,coverage.wang_positive,.35,color=teal,label='Wang positive')
axs[0].barh(y-.19,coverage.hpa_positive,.35,color=blue,label='MannLab positive')
axs[0].axvline(int(coverage.complete_both.iloc[0]),color=orange,ls='--',lw=2,label='Complete in both, all 13')
axs[0].set_yticks(y,[t.capitalize() for t in coverage.tissue]);axs[0].invert_yaxis();axs[0].set_xlim(0,13000);axs[0].set_xlabel('Genes with positive measured intensity');axs[0].set_title('Tissue-level detection coverage',loc='left');axs[0].legend(loc='upper center',bbox_to_anchor=(.5,-.12),ncol=3,fontsize=8,frameon=False);axs[0].grid(axis='x',alpha=.18);axs[0].set_axisbelow(True)
axs[1].barh(y,corr.spearman_across_matched_complete_genes,color=[orange if i<3 else '#89a9c5' for i in y],height=.58)
for i,v in enumerate(corr.spearman_across_matched_complete_genes):axs[1].text(v+.014,i,f'{v:.2f}',va='center',fontsize=9)
axs[1].set_yticks(y,[t.capitalize() for t in corr.tissue]);axs[1].invert_yaxis();axs[1].set_xlim(0,1);axs[1].set_xlabel('Spearman correlation (complete genes)');axs[1].set_title('Cross-atlas abundance ranks',loc='left');axs[1].grid(axis='x',alpha=.18);axs[1].set_axisbelow(True)
fig.text(.065,.955,'Coverage and assay agreement constrain portability',fontsize=17,weight='bold')
fig.text(.065,.91,'13 matched tissues · tissue-level abundance · 13,366 common identifiers before complete-case filtering',fontsize=10,color='#475569')
fig.text(.065,.038,'Positive cells are measured values, not biological presence/absence. Agreement is descriptive; complete cases favor detectable proteins.',fontsize=9,color='#475569')
fig.savefig(ROOT/'coverage.png',dpi=160,bbox_inches='tight',pad_inches=.18);plt.close(fig)
# Standalone HTML, inline data only, control filtering and derived calculations.
data=panels.to_json(orient='records')
sdata=summary.to_json(orient='records')
html_doc='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Proteome panel robustness</title><style>
:root{font-family:system-ui,sans-serif;color:#223449;background:#edf2f6}*{box-sizing:border-box}body{margin:0}main{max-width:1140px;margin:0 auto;padding:28px}header{background:#17324b;color:white;padding:28px;border-radius:14px}header p{color:#d6e6f1;max-width:850px;line-height:1.55}h1{font-size:30px;margin:0}h2{font-size:20px}section{background:white;border-radius:14px;padding:22px;margin-top:16px}label{font-weight:650;display:block;margin-bottom:6px}select{padding:10px;border:1px solid #b5c7d7;border-radius:8px;background:white;color:#17324b;min-width:200px}.controls{display:flex;gap:24px;flex-wrap:wrap}.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:12px;margin-top:18px}.metric{padding:18px;border-radius:10px;background:#f3f7f9}.metric strong{display:block;font-size:28px}.metric span{font-size:13px;color:#52677c}.notice{background:#fff3dc;border-left:4px solid #d98228;padding:14px;line-height:1.5}table{border-collapse:collapse;width:100%;font-size:14px}td,th{text-align:right;border-bottom:1px solid #e3e9ed;padding:10px}td:first-child,th:first-child{text-align:left}th{background:#eef4f7}.scroll{overflow-x:auto}.bar{display:flex;align-items:center;gap:8px;margin:8px 0}.bar label{font-weight:500;width:160px;margin:0;font-size:13px}.track{height:20px;background:#edf2f6;flex:1;border-radius:5px;overflow:hidden}.fill{height:20px;background:#087b83}.fill.hpa{background:#3955a0}.bar b{min-width:48px;font-size:13px;text-align:right}footer{padding:24px 4px;font-size:12px;color:#475569;line-height:1.5}a{color:#145782}@media(max-width:720px){main{padding:12px}.cards{grid-template-columns:1fr}.bar label{width:110px}h1{font-size:24px}}
</style></head><body><main><header><h1>Proteome tissue-panel robustness</h1><p>Wang 2019 and MannLab / Human Protein Atlas v26.0 · 2,787 common complete genes · 13 tissues · controlled comparator removal and cross-atlas confirmation</p></header>
<section><div class="notice"><strong>Prespecified primary outcome:</strong> zero matched cross-atlas new calls at the fourfold threshold. The twofold sensitivity must not replace the primary endpoint.</div><h2>Explore prespecified comparisons</h2><div class="controls"><div><label for="mode">Threshold / sensitivity</label><select id="mode"><option value="primary">4-fold (primary)</option><option value="2-fold">2-fold</option><option value="8-fold">8-fold</option><option value="tissue median centered">4-fold, tissue median-centered</option></select></div><div><label for="target">GI target</label><select id="target"><option value="all">All three targets</option><option>colon</option><option>duodenum</option><option>stomach</option></select></div></div>
<div class="cards" id="cards"></div><h2>New calls by source</h2><div id="bars"></div><p id="explanation"></p><div class="scroll"><table><thead><tr><th>Target</th><th>Wang full</th><th>MannLab full</th><th>Wang GI new</th><th>MannLab GI new</th><th>Both GI new</th><th>Both control mean</th></tr></thead><tbody id="rows"></tbody></table></div></section>
<section><h2>Coverage and concordance</h2><img src="coverage.png" alt="Protein measurement coverage and cross-atlas Spearman correlations by tissue" style="width:100%;height:auto"><p>Complete-case analysis avoids treating missing intensities as absence, but favors abundant measurable genes.</p></section>
<footer>Source: Wang et al., Molecular Systems Biology (2019), <a href="https://doi.org/10.15252/msb.20188503">DOI</a>; Weiss et al., bioRxiv (2026), <a href="https://doi.org/10.64898/2026.05.26.727663">DOI</a>; Human Protein Atlas <a href="https://www.proteinatlas.org/humanproteome/tissue/data">v26.0 data</a>. Research only, not clinical. Data summary files and documentation accompany this report.</footer></main><script>
const panels=__DATA__;const summaries=__SUMMARY__;
const labels={wang_new:'Wang GI',hpa_new:'MannLab GI',confirmed_new:'Both GI'};
const mode=document.getElementById('mode'),target=document.getElementById('target');
const num=(n,d=2)=>Number(n).toFixed(d);function render(){const a=panels.filter(r=>r.mode===mode.value&&(target.value==='all'||r.target===target.value));const t=a.filter(r=>r.panel==='GI removal');const c=a.filter(r=>r.panel==='control');const n=t[0].genes*t.length;const sum=(arr,k)=>arr.reduce((acc,r)=>acc+r[k],0);const tg=sum(t,'confirmed_new'),cg=sum(c,'confirmed_new')/45;const td=1000*(tg-cg)/n;
document.getElementById('cards').innerHTML=[['GI confirmed',tg],['Control expected',num(cg)],['Difference / 1,000',num(td,3)]].map(([l,v])=>'<div class="metric"><strong>'+v+'</strong><span>'+l+'</span></div>').join('');
const vals=[['Wang GI removal',sum(t,'wang_new'),''],['Wang control mean',sum(c,'wang_new')/45,''],['MannLab GI removal',sum(t,'hpa_new'),'hpa'],['MannLab control mean',sum(c,'hpa_new')/45,'hpa']];const max=Math.max(1,...vals.map(v=>v[1]));document.getElementById('bars').innerHTML=vals.map(([l,v,k])=>'<div class="bar"><label>'+l+'</label><div class="track"><div class="fill '+k+'" style="width:'+100*v/max+'%"></div></div><b>'+num(v,1)+'</b></div>').join('');
document.getElementById('rows').innerHTML=t.map(r=>{const cc=c.filter(q=>q.target===r.target);return '<tr><td>'+r.target+'</td>'+[r.wang_full,r.hpa_full,r.wang_new,r.hpa_new,r.confirmed_new,num(sum(cc,'confirmed_new')/45)].map(x=>'<td>'+x+'</td>').join('')+'</tr>'}).join('');
document.getElementById('explanation').textContent=n.toLocaleString()+' gene-target units; 45 non-luminal comparator pairs per target. Values are finite-atlas counts, not population estimates.';
}mode.addEventListener('change',render);target.addEventListener('change',render);render();
</script></body></html>'''
(ROOT/'report.html').write_text(html_doc.replace('__DATA__',data).replace('__SUMMARY__',sdata))
print('Created primary.png, coverage.png and report.html')
