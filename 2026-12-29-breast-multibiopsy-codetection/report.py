"""Create publication-style aggregate figures and self-contained offline explorer."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
df=pd.read_csv(ROOT/'rates.csv')
p=df[df.subset=='All eligible'].copy()
labels=['MSK 2018','MBCproject 2021']
palette=['#087b83','#6655a2']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','text.color':'#213247','axes.labelcolor':'#213247','xtick.color':'#344759','ytick.color':'#344759','axes.edgecolor':'#9fb2c1','axes.axisbelow':True})
fig,axs=plt.subplots(1,2,figsize=(12,5.0),layout='constrained',gridspec_kw={'width_ratios':[1.05,1]})
fig.get_layout_engine().set(rect=(0,.07,1,.92))
fig.suptitle('Cross-specimen-only co-detection across repeated breast tumor biopsies',x=.035,ha='left',fontweight='bold',fontsize=14)
ax=axs[0]
for i,(_,r) in enumerate(p.iterrows()):
    v=r.incidence*100; lo=r.wilson_low*100;hi=r.wilson_high*100
    ax.errorbar(v,i,xerr=[[v-lo],[hi-v]],fmt='o',c=palette[i],capsize=5,ms=8,lw=2.2)
    ax.text(hi+.8,i,f'{v:.1f}% ({int(r.any_cross_only)}/{int(r.patients)})',va='center',size=10)
ax.axvline(5,color='#cc7a24',lw=1.6,ls='--',label='Prespecified 5% benchmark')
ax.set_yticks([0,1],labels);ax.invert_yaxis();ax.set_xlim(0,29);ax.set_ylim(1.6,-.6);ax.set_xlabel('Patients with ≥1 cross-specimen-only pair (%)')
ax.set_title('Patient-level incidence · Wilson 95% CI',loc='left',pad=12);ax.grid(axis='x',alpha=.18);ax.legend(frameon=False,loc='lower right',fontsize=8.5)
ax=axs[1]
y=np.arange(2);a=p.supported_pairs.astype(int).to_numpy();b=p.cross_only_pairs.astype(int).to_numpy()
ax.barh(y,a,height=.52,color='#4a8f98',label='Observed together in ≥1 specimen')
ax.barh(y,b,left=a,height=.52,color='#dc8b3d',label='Cross-specimen only')
for i,(s,d) in enumerate(zip(a,b)):
    ax.text(s/2,i,str(s),ha='center',va='center',color='white',fontweight='bold')
    ax.text(s+d+3,i,f'{d}/{s+d} ({d/(s+d):.1%})',va='center',fontsize=9.8)
ax.set_yticks(y,labels);ax.invert_yaxis();ax.set_xlim(0,238);ax.set_ylim(1.6,-.6)
ax.set_title('Patient–gene-pair counts',loc='left',pad=12);ax.set_xlabel('Pairs detected in patient-level union');ax.grid(axis='x',alpha=.18);ax.legend(frameon=False,loc='lower right',fontsize=8.5)
fig.text(.035,.008,'Ten fixed genes. Cohorts shown separately; patient overlap unknown. Neither exact binomial test supports >5% at α=0.05. Bulk co-detection is not same-cell evidence.',fontsize=8.3,color='#475569')
fig.savefig(ROOT/'primary.png',dpi=170,bbox_inches='tight',pad_inches=.13);plt.close(fig)
# Selected prespecified sensitivity groups, other groups remain in rates.csv.
order=['All eligible','Exactly 2','3+ samples','Strict variant class','Explicit somatic status','Primary + metastasis','Primary only','Metastasis only']
fig,axs=plt.subplots(1,2,figsize=(12.8,5.8),sharey=True,layout='constrained')
fig.get_layout_engine().set(rect=(0,.06,1,.92))
fig.suptitle('Patient-level prevalence: prespecified sensitivity analyses',fontsize=14,fontweight='bold',x=.035,ha='left')
for i,(study,ax) in enumerate(zip(p.study,axs)):
    for y,subset in enumerate(order):
        match=df[(df.study==study)&(df.subset==subset)]
        if match.empty or not pd.notna(match.iloc[0].incidence):
            ax.text(1.2,y,'Unavailable',color='#94a3b8',va='center',fontsize=9)
            continue
        r=match.iloc[0];v,lo,hi=(r[x]*100 for x in ('incidence','wilson_low','wilson_high'))
        ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',color=palette[i],lw=2,ms=6,capsize=3)
        ax.text(hi+.7,y,f'{int(r.any_cross_only)}/{int(r.patients)}',va='center',fontsize=9)
    ax.axvline(5,color='#cc7a24',ls='--',lw=1.3);ax.set_xlim(0,38)
    ax.set_title(labels[i],loc='left',pad=12);ax.set_xlabel('Incidence (%) · Wilson 95% CI');ax.grid(axis='x',alpha=.19)
axs[0].set_yticks(range(len(order)),order);axs[0].set_ylim(len(order)-.5,-.5)
fig.text(.035,.007,'Exact two-sample restriction and stricter mutation classes retain the qualitative pattern. Subgroups are descriptive; no pairwise statistical claims.',fontsize=8.5,color='#475569')
fig.savefig(ROOT/'sensitivity.png',dpi=170,bbox_inches='tight',pad_inches=.13);plt.close(fig)
# Offline HTML view, no external JS, no identifiers.
payload=df.to_json(orient='records').replace('</','<\\/')
template='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Multibiopsy co-detection audit</title><style>
*{box-sizing:border-box}body{margin:0;background:#eef4f5;color:#203449;font:16px/1.5 system-ui,sans-serif}main{max-width:1080px;margin:auto;padding:34px 18px}h1{font-size:clamp(25px,4vw,40px);line-height:1.15;margin:8px 0 14px}h2{font-size:20px;margin:0 0 12px}p{margin:8px 0}small,footer{color:#51677a}section{background:white;border:1px solid #d5e1e6;border-radius:12px;padding:22px;margin:16px 0}.eyebrow{font-size:12px;text-transform:uppercase;color:#087b83;letter-spacing:.12em;font-weight:700}.controls{display:flex;gap:14px;flex-wrap:wrap}label{display:grid;gap:5px;font-weight:650;flex:1;min-width:170px}select{font:inherit;padding:9px;border:1px solid #9cb3c0;border-radius:6px;background:white;color:#203449}.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:12px;margin-top:18px}.kpis div{background:#edf5f6;padding:14px;border-radius:8px}.kpis strong{font-size:26px;display:block;font-variant-numeric:tabular-nums}.bar{height:26px;background:#e1e8ee;border-radius:4px;overflow:hidden;display:flex}.bar span{height:100%}.legend{display:flex;gap:14px;flex-wrap:wrap;font-size:14px}.key{width:10px;height:10px;display:inline-block;margin-right:6px}.notice{border-left:4px solid #d1883d;background:#fff7e9;padding:12px;color:#6d471d}.scroll{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}td,th{text-align:right;padding:10px;border-bottom:1px solid #dce4e9}td:first-child,th:first-child{text-align:left}.muted{color:#51677a}footer{font-size:13px;margin-top:10px}
</style></head><body><main><p class="eyebrow">Precision oncology · molecular cohort benchmark</p><h1>When patient-level gene co-detection spans different biopsies</h1><p>Mohd Ehtesham · public cBioPortal studies · 29 Dec 2026 · ten fixed breast cancer genes</p>
<section><h2>Compare cohorts and sensitivity definitions</h2><div class="controls"><label>Cohort<select id="study"><option value="breast_msk_2018">MSK 2018 (targeted sequencing)</option><option value="brca_mbcproject_2022">MBCproject 2021 (whole exome)</option></select></label><label>Analysis subset<select id="subset"></select></label></div><div class="kpis" id="kpi" aria-live="polite"></div><p class="muted" id="test"></p></section>
<section><h2>Gene-pair support</h2><div id="pair"></div><p class="legend"><span><i class="key" style="background:#4a8f98"></i>At least one jointly mutated specimen</span><span><i class="key" style="background:#dc8b3d"></i>Detected in patient union only</span></p><p class="muted">Each patient–gene pair contributes at most once; repeated specimens are not independent observations.</p></section>
<section><h2>Primary endpoints across cohorts</h2><div class="scroll"><table><thead><tr><th>Cohort</th><th>Patients</th><th>Any cross-only</th><th>Incidence</th><th>95% Wilson CI</th><th>Exact p (&gt;5%)</th></tr></thead><tbody id="primary"></tbody></table></div><p class="notice">Neither cohort demonstrated incidence above the prespecified 5% benchmark at α=0.05. Non-zero observed counts are not proof of a population rate exceeding the threshold. Same-specimen detection is still not same-cell co-occurrence.</p></section>
<footer>Source: cBioPortal public MSK and MBCproject cohorts. Raw data excluded. MBCproject mutation status unspecified, gene coverage nominal from WES design; no individual clinical outcomes or clinical recommendations. See README.md and PROTOCOL.md.</footer></main>
<script>
const data=__DATA__,study=document.getElementById("study"),sub=document.getElementById("subset"), pct=x=>Number.isFinite(x)?(100*x).toFixed(1)+"%":"—", num=x=>Number.isFinite(x)?x.toLocaleString("en-US"):"—", label={breast_msk_2018:"MSK 2018",brca_mbcproject_2022:"MBCproject 2021"};
const byid=id=>document.getElementById(id);
function options(){sub.innerHTML=data.filter(r=>r.study===study.value).map(r=>'<option>'+r.subset+'</option>').join("");render()}
function render(){const r=data.find(x=>x.study===study.value&&x.subset===sub.value);if(r.suppressed){byid("kpi").innerHTML='<div>Eligible patients<strong>'+num(r.patients)+'</strong>Unavailable or small subset</div>';byid("test").textContent="No estimate displayed.";byid("pair").textContent="Not estimable under this subset.";return}
byid("kpi").innerHTML=[["Patients",num(r.patients)],["Any cross-only",num(r.any_cross_only)],["Incidence",pct(r.incidence)],["95% Wilson interval",pct(r.wilson_low)+"–"+pct(r.wilson_high)]].map(x=>'<div>'+x[0]+'<strong>'+x[1]+'</strong></div>').join("");
byid("test").textContent=r.p_gt5!==null?"Exact one-sided binomial test against 5%: p = "+r.p_gt5.toFixed(3)+".":"Descriptive sensitivity subset; no hypothesis test.";
const f=r.union_pairs?r.supported_pairs/r.union_pairs:0;
byid("pair").innerHTML='<p><b>'+num(r.supported_pairs)+' supported / '+num(r.union_pairs)+' total</b> · '+num(r.cross_only_pairs)+' cross-only ('+pct(r.weighted_unresolved_fraction)+')</p><div class="bar" role="img" aria-label="Share of supported and cross-only pairs"><span style="background:#4a8f98;width:'+100*f+'%"></span><span style="background:#dc8b3d;width:'+100*(r.union_pairs?1-f:0)+'%"></span></div>';}
byid("primary").innerHTML=data.filter(x=>x.subset==="All eligible").map(x=>'<tr><td>'+label[x.study]+'</td><td>'+num(x.patients)+'</td><td>'+num(x.any_cross_only)+'</td><td>'+pct(x.incidence)+'</td><td>'+pct(x.wilson_low)+'–'+pct(x.wilson_high)+'</td><td>'+x.p_gt5.toFixed(3)+'</td></tr>').join("");
study.addEventListener("change",options);sub.addEventListener("change",render);options();
</script></body></html>'''
# no external references, no network or individual rows
(ROOT/'report.html').write_text(template.replace('__DATA__',payload),encoding='utf-8')
print('Created primary.png, sensitivity.png, report.html')
