"""Ceramide reference-panel cross-analyte transfer; original analysis.

All data stay local. Public outputs contain only aggregate summaries.
Run from any directory with python analysis.py.
"""
from pathlib import Path
import hashlib
import json
import platform
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import openpyxl

ROOT = Path(__file__).resolve().parent
FILE = ROOT / 'data' / '41467_2024_52087_MOESM3_ESM.xlsx'
TARGETS = ['16:0','18:0','24:0','24:1']
MATS = ['SRM','hTAG','DB','YAA']
COLS = pd.MultiIndex.from_product([MATS,TARGETS], names=['matrix','target'])
SEED = 20261231
N_BOOT = 2000

def read_panel(sheet, value, modal_protocol=False):
    """Select one fixed protocol/contribution per unique lab before inspecting values."""
    raw = pd.read_excel(FILE, sheet_name=sheet, dtype={'LabId':str})
    expected = {'LabNum','LabId','Protocol','SampleType','CeramideName',value,'Outlier'}
    if not expected.issubset(raw.columns): 
        raise ValueError(f'Unexpected source schema: {sheet}')
    assert not raw[['LabNum','LabId','Protocol','SampleType','CeramideName']].isna().any().any()
    raw['target'] = raw.CeramideName.str.replace('Cer 18:1;O2/','', regex=False)
    assert set(raw.target) == set(TARGETS)
    assert set(raw.SampleType) == set(MATS)
    assert set(raw.Protocol) == {'SOP','OTHER'}
    # 39 LabId panels, but source protocol labels vary across cells within two panels.
    # Primary uses literal protocol labels. Optional post-schema sensitivity uses
    # modal label for each coherent LabNum/LabId panel, not concentration values.
    source_panels = raw[['LabNum','LabId']].drop_duplicates().shape[0]
    source_tuples = raw[['LabNum','LabId','Protocol']].drop_duplicates().shape[0]
    discordant = int((raw.groupby(['LabNum','LabId']).Protocol.nunique()>1).sum())
    if modal_protocol:
        if raw.duplicated(['LabNum','LabId','SampleType','target']).any():
            raise ValueError('Cannot use modal protocol with overlapping panel cells')
        mode = raw.groupby(['LabNum','LabId']).Protocol.transform(lambda x: x.mode().iloc[0])
        raw['Protocol'] = mode
    keys = ['LabNum','LabId','Protocol']
    dups = raw.duplicated(keys+['SampleType','target']).sum()
    if dups:
        raise ValueError('Unexpected duplicate averaged source rows; do not silently reweight')
    contributions = raw[keys].drop_duplicates().assign(
        order=lambda d:d.Protocol.map({'SOP':0,'OTHER':1}))
    chosen = (contributions.sort_values(['LabNum','order','LabId'])
              .drop_duplicates('LabNum').drop(columns='order'))
    selected = raw.merge(chosen,on=keys,how='inner',validate='many_to_one')
    selected['value'] = pd.to_numeric(selected[value],errors='coerce')
    invalid = ~np.isfinite(selected.value) | (selected.value <= 0)
    selected.loc[invalid,'value'] = np.nan
    wide = selected.pivot(index='LabNum',columns=['SampleType','target'],values='value')
    wide = wide.reindex(columns=COLS)
    eligible = wide.dropna()
    protocol = chosen.set_index('LabNum').Protocol.reindex(eligible.index)
    flags = selected.Outlier.astype(str).str.lower().eq('true')
    retained_flags = flags & selected.LabNum.isin(eligible.index)
    counts = dict(sheet=sheet, modal_protocol_sensitivity=modal_protocol, raw_rows=len(raw),
        source_contributions=source_panels, source_protocol_tuples=source_tuples, discordant_protocol_panels=discordant,
        source_labs=raw.LabNum.nunique(), selected_contributions=len(chosen),
        selected_rows=len(selected), duplicate_rows=int(dups),
        invalid_selected_values=int(invalid.sum()), incomplete_labs=len(wide)-len(eligible),
        eligible_labs=len(eligible), eligible_SOP=int(protocol.eq('SOP').sum()),
        eligible_OTHER=int(protocol.eq('OTHER').sum()),
        source_outlier_flags=int(raw.Outlier.astype(str).str.lower().eq('true').sum()),
        retained_source_outlier_flags=int(retained_flags.sum()))
    return eligible, protocol, counts

def evaluate(a):
    """Evaluate a complete n_lab x 4_matrix x 4_target array.
    Benchmarks exclude focal lab; correction uses other target SRM values only.
    Returns target-matrix deviations (n_lab x 3 x 4).
    """
    a = np.asarray(a, dtype=float)
    if a.ndim!=3 or a.shape[1:]!=(4,4) or len(a)<2 or not np.all(np.isfinite(a)&(a>0)):
        raise ValueError('Need >=2 labs with all 16 positive finite cells')
    raw, adjusted, same = [np.empty((len(a),3,4)) for _ in range(3)]
    factors = np.empty((len(a),4))
    for l in range(len(a)):
        # Median in concentration space BEFORE log, as prespecified.
        med = np.median(np.delete(a,l,axis=0),axis=0)
        ref = np.log2(a[l,0] / med[0])
        signed = np.log2(a[l,1:] / med[1:])
        for i in range(4):
            factor = np.median(np.delete(ref,i))
            factors[l,i] = factor
            raw[l,:,i] = np.abs(signed[:,i])
            adjusted[l,:,i] = np.abs(signed[:,i]-factor)
            same[l,:,i] = np.abs(signed[:,i]-ref[i])
            # Independent arithmetic check: correction in concentration space.
            check = np.abs(np.log2((a[l,1:,i]/2**factor)/med[1:,i]))
            np.testing.assert_allclose(check, adjusted[l,:,i], rtol=1e-10, atol=1e-12)
    return raw,adjusted,same,factors

def metrics(raw,adj,same, label):
    d = (raw-adj).mean(axis=(1,2))
    ctrl = (raw-same).mean(axis=(1,2))
    rng = np.random.default_rng(SEED)
    boot = rng.choice(d,size=(N_BOOT,len(d)),replace=True).mean(axis=1)
    drop_one = (d.sum()-d)/(len(d)-1)
    return dict(label=label,labs=len(d),paired_cells=int(raw.size),
        baseline_mae_log2=float(raw.mean()),cross_analyte_mae_log2=float(adj.mean()),
        same_target_mae_log2=float(same.mean()),improvement_log2=float(d.mean()),
        percent_baseline_reduction=float(100*d.mean()/raw.mean()) if raw.mean() else None,
        conditional_bootstrap_low=float(np.quantile(boot,.025)),conditional_bootstrap_high=float(np.quantile(boot,.975)),
        labs_improved=int((d>1e-12).sum()),labs_worsened=int((d < -1e-12).sum()),
        labs_unchanged=int((np.abs(d)<=1e-12).sum()),median_lab_improvement=float(np.median(d)),
        drop_one_lab_mean_min=float(drop_one.min()),drop_one_lab_mean_max=float(drop_one.max()),
        same_target_improvement_log2=float(ctrl.mean()))

def computed(w):
    return evaluate(w.to_numpy().reshape(-1,4,4))

def charts(raw,adj,same,by,summary):
    plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
                         'font.size':11, 'axes.labelcolor':'#25374c','xtick.color':'#25374c','ytick.color':'#25374c'})
    colors=['#64748b','#087f8c','#aa7648']
    fig,ax=plt.subplots(1,2,figsize=(11.5,4.6),layout='constrained',gridspec_kw={'width_ratios':[1,1.35]})
    means=[raw.mean(),adj.mean(),same.mean()]
    bars=ax[0].bar(['Unadjusted','Other-analyte\ncorrection','Same-target\ncontrol'],means,color=colors,width=.68)
    ax[0].bar_label(bars,fmt='%.3f',padding=4)
    ax[0].set_ylim(0,max(means)*1.18);ax[0].set_ylabel('Mean absolute log₂ deviation')
    ax[0].set_title('A. Mean error vs other-lab consensus',loc='left',fontsize=12,fontweight='bold')
    ax[0].grid(axis='y',alpha=.2); ax[0].set_axisbelow(True)
    d=(raw-adj).mean(axis=(1,2))
    ax[1].hist(d,bins=11,color=colors[1],edgecolor='white')
    ax[1].axvline(0,color='#475569',lw=1.3);ax[1].axvline(d.mean(),color='#b45309',lw=2,label=f'Mean {d.mean():+.3f}')
    ax[1].set_xlabel('Lab-level improvement (log₂ error before − after)')
    ax[1].set_ylabel('Number of laboratories');ax[1].legend(frameon=False)
    ax[1].set_title('B. Distribution across distinct labs',loc='left',fontsize=12,fontweight='bold')
    fig.suptitle(f'Cross-analyte reference adjustment | {len(d)} labs, 3 held-out matrices',fontsize=15,fontweight='bold')
    fig.savefig(ROOT/'primary.png',dpi=170,bbox_inches='tight');plt.close(fig)
    matrix=by.pivot(index='matrix',columns='ceramide',values='improvement_log2').reindex(index=MATS[1:],columns=TARGETS)
    v=max(abs(matrix.to_numpy()).max(),.01)
    fig,ax=plt.subplots(figsize=(8.2,4.2),layout='constrained')
    im=ax.imshow(matrix,cmap='RdBu',vmin=-v,vmax=v,aspect='auto')
    for y in range(3):
        for x in range(4):
            val=matrix.iloc[y,x]
            ax.text(x,y,f'{val:+.3f}',ha='center',va='center',color='white' if abs(val)>.6*v else '#18263c',fontweight='bold')
    ax.set_xticks(range(4),[f'Cer {t}' for t in TARGETS]);ax.set_yticks(range(3),MATS[1:])
    ax.set_title('Held-out matrix × target: improvement in log₂ error',loc='left',fontweight='bold')
    fig.colorbar(im,ax=ax,shrink=.8,label='Before − after | positive improves')
    for s in ax.spines.values():s.set_visible(False)
    fig.savefig(ROOT/'matrix_target.png',dpi=170,bbox_inches='tight');plt.close(fig)

def main():
    p=json.loads((ROOT/'provenance.json').read_text())
    sha=next(d['sha256'] for d in p['files'] if d['name']==FILE.name)
    assert hashlib.sha256(FILE.read_bytes()).hexdigest()==sha, 'Input fingerprint mismatch'
    multi,proto,q1=read_panel('Multi Point Conc','ConcMultiPoint')
    single,proto2,q2=read_panel('Single Point Conc','ConcSinglePoint')
    modal,_,q3=read_panel('Multi Point Conc','ConcMultiPoint',modal_protocol=True)
    pd.DataFrame([q1,q2,q3]).to_csv(ROOT/'qc.csv',index=False)
    if len(multi)<15: raise RuntimeError('No-go: fewer than 15 complete eligible laboratories')
    raw,adj,same,factors=computed(multi)
    primary=metrics(raw,adj,same,'Primary: multipoint, SOP preferred')
    subsets=[primary]
    for part in ('SOP','OTHER'):
        w=multi.loc[proto.eq(part)]
        if len(w)>=5: subsets.append(metrics(*computed(w)[:3],f'Multipoint, {part} only'))
    if len(single)>=15: subsets.append(metrics(*computed(single)[:3],'Single-point, SOP preferred'))
    # Additional explicitly exploratory sensitivity prompted by source protocol inconsistency.
    if len(modal)>=15: subsets.append(metrics(*computed(modal)[:3],'Exploratory: modal protocol by contribution'))
    # Refit reference medians and predictions after omitting each lab entirely.
    a=multi.to_numpy().reshape(-1,4,4)
    refit=[]
    for l in range(len(a)):
        r,c,_,_=evaluate(np.delete(a,l,axis=0))
        refit.append(float((r-c).mean()))
    pd.DataFrame([dict(scenario='Exploratory: omit each lab and refit other-lab medians',
         runs=len(refit),min_improvement=min(refit),max_improvement=max(refit),
         median_improvement=float(np.median(refit))) ]).to_csv(ROOT/'refit_sensitivity.csv',index=False)
    pd.DataFrame(subsets).to_csv(ROOT/'sensitivity.csv',index=False,float_format='%.9g')
    by=pd.DataFrame([dict(matrix=m,ceramide=t,labs=len(multi),
        raw_mae_log2=raw[:,k,i].mean(),corrected_mae_log2=adj[:,k,i].mean(),
        same_target_mae_log2=same[:,k,i].mean(),improvement_log2=(raw[:,k,i]-adj[:,k,i]).mean())
        for k,m in enumerate(MATS[1:]) for i,t in enumerate(TARGETS)])
    by.to_csv(ROOT/'matrix_target.csv',index=False,float_format='%.9g')
    eda=[dict(matrix=m,ceramide=t,labs=len(multi),
           median_umol_L=multi[(m,t)].median(),q1_umol_L=multi[(m,t)].quantile(.25),
           q3_umol_L=multi[(m,t)].quantile(.75),
           iqr_umol_L=multi[(m,t)].quantile(.75)-multi[(m,t)].quantile(.25))
           for m,t in COLS]
    pd.DataFrame(eda).to_csv(ROOT/'eda.csv',index=False,float_format='%.9g')
    mat=by.groupby('matrix',sort=False).agg(improvement_log2=('improvement_log2','mean'),
         baseline_mae_log2=('raw_mae_log2','mean'),adjusted_mae_log2=('corrected_mae_log2','mean')).reset_index()
    mat.to_csv(ROOT/'matrix_summary.csv',index=False,float_format='%.9g')
    result={'primary':primary,'qc':[q1,q2,q3],
            'exploratory_refit_range':[min(refit),max(refit)],
            'subgroup_cells_improved':int(by.improvement_log2.gt(0).sum()),
            'seed':SEED,'bootstrap_replicates':N_BOOT,
            'input_sha256':sha,'software':dict(python=platform.python_version(),pandas=pd.__version__,
                  numpy=np.__version__,matplotlib=matplotlib.__version__,openpyxl=openpyxl.__version__)}
    (ROOT/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    charts(raw,adj,same,by,primary)
    print(json.dumps(result,indent=2))
    print('All primary and arithmetic checks passed; outputs contain no lab IDs.')

if __name__=='__main__': main()
