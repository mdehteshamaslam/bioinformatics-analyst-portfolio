"""Prespecified paired contrast transfer study; no model IDs exported."""
from pathlib import Path
import itertools, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from prepare import DATA

ROOT=Path(__file__).resolve().parent
SEED=20270101
EPS=1e-12
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'figure.dpi':140,'savefig.dpi':170,'axes.titleweight':'bold'})

def rank_panel(panel, discovery=1, min_range=0):
    x=panel.copy()
    group=x.groupby(['drug','lineage'],observed=True)
    n=group.model.transform('size')
    disc=f'auc{discovery}'
    spread=group[disc].transform('max')-group[disc].transform('min')
    mask=(n>=12)&(spread>0)&(spread>=min_range-EPS)
    x=x.loc[mask].copy()
    group=x.groupby(['drug','lineage'],observed=True)
    n=group.model.transform('size')
    for i in (1,2):
        x[f'p{i}']=(n-group[f'auc{i}'].rank(method='average',ascending=True))/(n-1)
    return x

def match_events(ranked, discovery=1, threshold=.4, reverse_anchor=False):
    """Validation ranks used only when extracting outcomes for already-selected controls."""
    rows=[]; eligible=0
    validate=3-discovery
    for model,g in ranked.groupby('model', sort=True):
        g=g.sort_values('drug')
        names=g.drug.to_numpy(dtype=str)
        target=g.target.to_numpy(dtype=str)
        pathway=g.pathway.to_numpy(dtype=str)
        ds=g[f'p{discovery}'].to_numpy()
        # cache eligible-control sets per anchor and sign
        universe={}
        for indices in g.groupby(['target','pathway'],sort=True).indices.values():
            for a,b in itertools.combinations(indices,2):
                if reverse_anchor:
                    a,b=b,a
                d=ds[a]-ds[b]
                if abs(d)<threshold-EPS:
                    continue
                eligible+=1
                sign=np.sign(d)
                key=(a,sign)
                if key not in universe:
                    delta=ds[a]-ds
                    allowed=(target!=target[a])&(pathway!=pathway[a])&(np.sign(delta)==sign)&(np.abs(delta)>=threshold-EPS)
                    universe[key]=(np.flatnonzero(allowed),delta)
                candidates,delta=universe[key]
                if not len(candidates):
                    continue
                differences=np.abs(delta[candidates]-d)
                best=differences.min()
                if best>.05+EPS:
                    continue
                # candidates already in lexicographic order
                c=candidates[np.flatnonzero(differences<=best+EPS)[0]]
                rows.append((model,g.lineage.iloc[0],target[a],pathway[a],names[a],names[b],names[c],d,delta[c]))
    columns=['model','lineage','target','pathway','anchor','same','control','d_same','d_control']
    events=pd.DataFrame(rows,columns=columns)
    if len(events):
        # Join validation ranks only after matching has finished.
        validation=ranked.set_index(['model','drug'])[f'p{validate}']
        def v(which):
            idx=pd.MultiIndex.from_arrays([events.model,events[which]])
            return validation.reindex(idx).to_numpy()
        va=v('anchor')
        events['v_same']=va-v('same')
        events['v_control']=va-v('control')
        assert events[['v_same','v_control']].notna().all().all()
    else:
        events['v_same']=pd.Series(dtype=float)
        events['v_control']=pd.Series(dtype=float)
    return events,eligible

def outcomes(events, cutoff=.25):
    e=events.copy()
    for k in ['same','control']:
        e[f'r_{k}']=(np.sign(e[f'v_{k}'])==np.sign(e[f'd_{k}'])) & (e[f'v_{k}'].abs()>=cutoff-EPS) & (e[f'v_{k}']!=0)
    e['difference']=e.r_same.astype(float)-e.r_control.astype(float)
    return e

def summary(events, cutoff=.25, primary=False):
    m=events.model.nunique(); t=events.target.nunique(); l=events.lineage.nunique()
    good=(m>=100 and t>=5 and l>=3 and len(events)>=200) if primary else (m>=30 and t>=3 and l>=2)
    result={'events':len(events),'models':m,'targets':t,'lineages':l,'estimable':good}
    if not good:
        return result
    o=outcomes(events,cutoff)
    model=o.groupby('model')[['r_same','r_control','difference']].mean()
    v=model.difference.to_numpy()
    rng=np.random.default_rng(SEED)
    boot=np.array([rng.choice(v,len(v),replace=True).mean() for _ in range(2000)])
    result.update({'same_model_rate':model.r_same.mean(),'control_model_rate':model.r_control.mean(),
      'paired_difference':v.mean(),'conditional_low':np.quantile(boot,.025),'conditional_high':np.quantile(boot,.975),
      'same_event_rate':o.r_same.mean(),'control_event_rate':o.r_control.mean(),
      'mean_abs_match_error':(o.d_same-o.d_control).abs().mean()})
    return result

def group_summary(events,key):
    rows=[]
    for label,e in outcomes(events).groupby(key,sort=True):
        model=e.groupby('model')[['r_same','r_control','difference']].mean()
        rows.append({key:label,'events':len(e),'models':len(model),'same_rate':model.r_same.mean(),
                     'control_rate':model.r_control.mean(),'paired_difference':model.difference.mean()})
    return pd.DataFrame(rows)

def export_csv(df,name):
    df.to_csv(ROOT/name,index=False,float_format='%.8f')

def run():
    panel=pd.read_pickle(DATA/'paired_local.pkl')
    qc=json.loads((DATA/'qc_local.json').read_text())
    ranked=rank_panel(panel)
    qc['rank_panel']={'rows':len(ranked),'models':int(ranked.model.nunique()),
      'drugs':int(ranked.drug.nunique()),'lineages':int(ranked.lineage.nunique()),
      'drug_lineage_groups':int(ranked.groupby(['drug','lineage']).ngroups),
      'excluded_paired_rows':len(panel)-len(ranked)}
    (ROOT/'qc.json').write_text(json.dumps(qc,indent=2)+'\n')
    coverage=ranked.groupby(['drug','lineage'],observed=True).agg(models=('model','size')).reset_index()
    # Only aggregate across each lineage; no model identifiers.
    g=ranked.groupby('lineage')
    cov=g.agg(paired_observations=('drug','size'),models=('model','nunique'),drugs=('drug','nunique')).reset_index()
    export_csv(cov,'lineage_coverage.csv')
    correlations=[]
    for (drug,lineage),x in ranked.groupby(['drug','lineage'],sort=True):
        r=x.p1.corr(x.p2) if x.p1.nunique()>1 and x.p2.nunique()>1 else np.nan
        correlations.append({'lineage':lineage,'n':len(x),'rho':r})
    correlations=pd.DataFrame(correlations)
    eda={'rank_panel_auc1_median':float(ranked.auc1.median()),'rank_panel_auc2_median':float(ranked.auc2.median()),
      'drug_lineage_group_size_median':float(coverage.models.median()),
      'drug_lineage_groups_with_defined_spearman':int(correlations.rho.notna().sum()),
      'median_drug_lineage_spearman':float(correlations.rho.median())}
    dose_panel=panel.loc[panel.low1.div(panel.low2).between(.5,2)&panel.high1.div(panel.high2).between(.5,2)]
    dose_ranked=rank_panel(dose_panel)
    eda['dose_sensitivity_coverage']={'paired_rows':len(dose_panel),'paired_models':int(dose_panel.model.nunique()),
      'paired_drugs':int(dose_panel.drug.nunique()),'rank_eligible_rows':len(dose_ranked),
      'rank_eligible_models':int(dose_ranked.model.nunique()),'rank_eligible_drugs':int(dose_ranked.drug.nunique()),
      'max_drugs_per_target_pathway':int(dose_ranked.groupby(['target','pathway']).drug.nunique().max()) if len(dose_ranked) else 0}
    (ROOT/'eda.json').write_text(json.dumps(eda,indent=2)+'\n')
    events,eligible=match_events(ranked)
    p=summary(events,primary=True)
    p.update({'eligible':eligible,'unmatched':eligible-len(events)})
    (ROOT/'primary.json').write_text(json.dumps(p,indent=2)+'\n')
    print('PRIMARY',json.dumps(p,indent=2),flush=True)
    if not p['estimable']:
        raise RuntimeError('Prespecified feasibility no-go: inspect primary.json; do not proceed.')
    targets=group_summary(events,'target'); lineages=group_summary(events,'lineage')
    export_csv(targets,'target_summary.csv'); export_csv(lineages,'lineage_summary.csv')
    results=[]
    def add(label,e,n,cutoff=.25):
        s=summary(e,cutoff)
        s.update({'analysis':label,'eligible':n,'unmatched':n-len(e)})
        results.append(s)
        print(label,s,flush=True)
    add('Primary',events,eligible)
    for label,disc,threshold,rev,r in [
        ('Reverse assay',2,.4,False,rank_panel(panel,discovery=2)),
        ('Reverse anchor',1,.4,True,ranked),
        ('Discovery 0.30',1,.30,False,ranked),
        ('Discovery 0.50',1,.50,False,ranked),
        ('No duplicate observations',1,.4,False,rank_panel(panel.loc[panel.rep1.eq(1)&panel.rep2.eq(1)])),
        ('Discovery AUC range >= 0.05',1,.4,False,rank_panel(panel,min_range=.05)),
        ('Dose ranges within 2x',1,.4,False,dose_ranked),
        ('Single-label targets',1,.4,False,rank_panel(panel.loc[~panel.target.str.contains(r'[,;/+]| and ',regex=True)]))
    ]:
        e,n=match_events(r,discovery=disc,threshold=threshold,reverse_anchor=rev)
        add(label,e,n)
    add('Validation sign only',events,eligible,0)
    add('Validation 0.35',events,eligible,.35)
    sensitivity=pd.DataFrame(results)
    export_csv(sensitivity,'sensitivity.csv')
    loo=[]
    for key in ('target','lineage'):
        for label in sorted(events[key].unique()):
            s=summary(events.loc[events[key]!=label])
            loo.append({'omitted_group':key,'omitted_label':label,**s})
    export_csv(pd.DataFrame(loo),'leave_one_out.csv')
    # Figures always regenerated from executed results, no identifiers.
    fig,axs=plt.subplots(1,2,figsize=(12,4.2),layout='constrained')
    axs[0].hist(ranked.auc1,bins=np.linspace(0,1,41),density=True,histtype='step',lw=2,label='GDSC1',color='#146c84')
    axs[0].hist(ranked.auc2,bins=np.linspace(0,1,41),density=True,histtype='step',lw=2,label='GDSC2',color='#da7c30')
    axs[0].set(title='Matched, rank-eligible AUC observations',xlabel='Normalized viability AUC',ylabel='Density')
    axs[0].legend(frameon=False)
    axs[1].hist(correlations.rho.dropna(),bins=np.linspace(-1,1,31),color='#146c84',alpha=.85)
    axs[1].axvline(eda['median_drug_lineage_spearman'],color='#da7c30',lw=2,label='Median')
    axs[1].set(title='Paired per-drug, per-lineage rank agreement',xlabel='Spearman correlation',ylabel='Drug–lineage groups')
    axs[1].legend(frameon=False)
    fig.savefig(ROOT/'01_eda.png'); plt.close(fig)

    mo=outcomes(events).groupby('model').difference.mean()
    fig,axs=plt.subplots(1,2,figsize=(10.8,4.7),layout='constrained')
    rates=[p['same_model_rate'],p['control_model_rate']]
    axs[0].bar(['Same target','Different pathway'],rates,color=['#146c84','#da7c30'],width=.57)
    axs[0].set(ylim=(0,1),ylabel='Model-weighted replication rate',title='Held-assay transfer')
    axs[0].yaxis.set_major_formatter(PercentFormatter(1))
    for i,r in enumerate(rates): axs[0].text(i,r+.025,f'{r:.1%}',ha='center',weight='bold')
    axs[1].hist(mo,bins=np.linspace(-1,1,31),color='#146c84')
    axs[1].axvline(0,color='#333333',lw=1,ls='--')
    axs[1].axvline(p['paired_difference'],color='#da7c30',lw=2,label=f"Mean: {p['paired_difference']*100:+.1f} pp")
    axs[1].set(title='Per-model paired differences',xlabel='Same target − control (rate units)',ylabel='Models')
    axs[1].legend(frameon=False)
    fig.suptitle(f"{p['events']:,} matched comparisons across {p['models']:,} models",weight='bold')
    fig.savefig(ROOT/'02_primary.png'); plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,6.3),layout='constrained')
    s=sensitivity.iloc[::-1].reset_index(drop=True)
    for i,row in s.iterrows():
        if row.estimable:
            ax.errorbar(row.paired_difference*100,i,
                xerr=[[max(0,100*(row.paired_difference-row.conditional_low))],[max(0,100*(row.conditional_high-row.paired_difference))]],
                fmt='o',color='#146c84' if row.analysis=='Primary' else '#4b6578',capsize=3)
        else:
            ax.text(-7,i,'not estimable',va='center',ha='center',fontsize=9)
    ax.axvline(0,color='#888888',ls='--')
    ax.set(yticks=range(len(s)),yticklabels=[f'{a} (n={m})' for a,m in zip(s.analysis,s.models)],
           xlabel='Model-weighted paired rate difference (percentage points)',title='Prespecified sensitivity analyses')
    ax.text(.02,-.10,'Bars: conditional model bootstrap intervals; not population inference.',transform=ax.transAxes,fontsize=9,color='#4b6578')
    fig.savefig(ROOT/'03_sensitivity.png'); plt.close(fig)

if __name__=='__main__':
    run()
