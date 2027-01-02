"""Prospective pathway reserve-transfer analysis. Run from any directory."""
import csv, gzip, io, itertools, json, math, re
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'raw'
def dump(name, record):
    (ROOT/name).write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')

def read_geo(name):
    metadata=defaultdict(list)
    with gzip.open(RAW/(name+'.txt.gz'),'rt') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): break
            if line.startswith('!Sample_'):
                key,*vals=next(csv.reader([line],delimiter='\t'))
                metadata[key].append(vals)
        lines=itertools.takewhile(lambda l:not l.startswith('!series_matrix_table_end'),f)
        df=pd.read_csv(io.StringIO(''.join(lines)),sep='\t',index_col=0)
    df.index=df.index.astype(str)
    if not df.index.is_unique or not df.columns.is_unique: raise ValueError('duplicate matrix IDs')
    assert list(df.columns)==metadata['!Sample_geo_accession'][0]
    return df,metadata

def metadata_rows(m):
    cols=m['!Sample_geo_accession'][0]
    out=[]
    for i,accession in enumerate(cols):
        row={'accession':accession,'title':m['!Sample_title'][0][i]}
        if '!Sample_description' in m: row['description']=m['!Sample_description'][0][i]
        for field in m['!Sample_characteristics_ch1']:
            k,v=field[i].split(': ',1); row[k]=v
        out.append(row)
    return out

def pairs_discovery(m):
    pairs=defaultdict(dict)
    for r in metadata_rows(m):
        if r['age']!='Young' or r['training state']!='Trained': continue
        match=re.search(r'AGEX_(Y[MF])_(T[34])_(\d+)_',r['description'])
        if not match: raise ValueError('unexpected discovery descriptor')
        sex,time,code=match.groups()
        assert (sex=='YM')==(r['gender']=='Male')
        assert (time=='T3')==(r['time point']=='Basal')
        assert (time=='T4')==(r['time point']=='4hrs post exercise')
        key=(r['gender'],code)
        if time in pairs[key]: raise ValueError('duplicate discovery visit')
        pairs[key][time]=r['accession']
    return [(key,v['T3'],v['T4']) for key,v in sorted(pairs.items()) if set(v)=={'T3','T4'}],len(pairs)

def pairs_validation(m):
    visits=defaultdict(dict)
    for r in metadata_rows(m):
        match=re.fullmatch(r'(\d+)([ABC])_([SEC])_(Pre|2\.5h|5h)',r['title'])
        if not match: raise ValueError('unexpected validation title')
        code,letter,group,time=match.groups()
        assert dict(A='Pre',B='2.5h',C='5h')[letter]==time
        assert r['gender']=='Male'
        expected='before training' if time=='Pre' else time[:-1]+' hours'+dict(S=' after last strength training session',E=' after last endurance training session',C=', sedentary control')[group]
        assert r['exercise state']==expected, (r['exercise state'],expected)
        key=(group,code)
        if time in visits[key]: raise ValueError('duplicate validation visit')
        visits[key][time]=r['accession']
    assert len({k[1] for k in visits})==len(visits)
    return [(key,v['Pre'],v['2.5h'],v['5h']) for key,v in sorted(visits.items()) if set(v)=={'Pre','2.5h','5h'}],len(visits)

def map_genes(df,platform,cols,log_transform):
    with gzip.open(RAW/(platform+'.annot.gz'),'rt') as f:
        for line in f:
            if line.startswith('!platform_table_begin'): break
        annot=pd.read_csv(io.StringIO(''.join(itertools.takewhile(lambda l:not l.startswith('!platform_table_end'),f))),sep='\t',dtype=str,usecols=['ID','Gene ID'],keep_default_na=False)
    assert annot.ID.is_unique
    map_=annot.set_index('ID')['Gene ID'].str.strip().reindex(df.index).fillna('')
    valid=map_.str.fullmatch(r'[1-9]\d*')
    x=df[cols].apply(pd.to_numeric,errors='coerce').replace([np.inf,-np.inf],np.nan)
    arr=x.to_numpy()
    qc={'total_array_rows':len(df),'total_array_samples':df.shape[1],'included_samples':len(cols),
        'numeric_missing_cells':int(np.isnan(arr).sum()),'nonpositive_cells':int((arr<=0).sum()),
        'submitted_values_min':float(np.nanmin(arr)),'submitted_values_median':float(np.nanmedian(arr)),'submitted_values_max':float(np.nanmax(arr)),
        'unmapped_or_ambiguous_rows':int((~valid).sum()),'unique_mapping_rows':int(valid.sum())}
    if log_transform: x=np.log2(x.where(x>0))
    collapsed=x.loc[valid].groupby(map_[valid],sort=True).median()
    qc.update(mapped_genes=len(collapsed),genes_with_incomplete_collapsed_values=int(collapsed.isna().any(axis=1).sum()))
    return collapsed.dropna(),qc

def paired(df,pairs,post_ix):
    return pd.DataFrame(np.column_stack([df[p[post_ix]].to_numpy()-df[p[1]].to_numpy() for p in pairs]),index=df.index,columns=pd.MultiIndex.from_tuples([p[0] for p in pairs],names=['group','code']))

def ranks(fc):
    return pd.DataFrame((stats.rankdata(fc.to_numpy(),axis=0,method='average')-1)/(len(fc)-1)-0.5,index=fc.index,columns=fc.columns)

def bh(p):
    a=np.asarray(p,float); q=np.full(len(a),np.nan); ok=np.flatnonzero(np.isfinite(a))
    ix=ok[np.argsort(a[ok],kind='stable')]
    q[ix]=np.minimum(1,np.minimum.accumulate((a[ix]*len(ix)/np.arange(1,len(ix)+1))[::-1])[::-1])
    return q

def load_pathways(universe):
    paths={}
    for line in (RAW/'pathways.gmt').read_text().splitlines():
        name,url,*ids=line.split('\t')
        title,release,wid,species=name.rsplit('%',3)
        if species!='Homo sapiens': raise ValueError('nonhuman pathway')
        if wid in paths: raise ValueError('duplicate pathway ID')
        paths[wid]=(title,set(ids)&universe)
    return paths

def select_panel(disc,paths,max_paths=24,fraction=1/3,jaccard=.25):
    gene_means=disc.mean(axis=1)
    rows=[]; eligible=[]
    for wid,(title,genes) in paths.items():
        if not 30<=len(genes)<=250: continue
        scores=disc.loc[sorted(genes)].mean(axis=0).to_numpy()
        mean=scores.mean(); p=stats.ttest_1samp(scores,0).pvalue
        rows.append(dict(pathway=wid,title=title,n_genes=len(genes),discovery_mean_rank=mean,p=p))
        if abs(mean)>=.035: eligible.append((wid,genes,float(mean)))
    report=pd.DataFrame(rows).sort_values('pathway').reset_index(drop=True)
    report['q_bh']=bh(report.p)
    selected=[]
    for wid,genes,mean in sorted(eligible,key=lambda x:(-abs(x[2]),x[0])):
        if any(len(genes&p['full'])/len(genes|p['full'])>jaccard for p in selected): continue
        sign=1 if mean>0 else -1
        drivers=set(sorted(genes,key=lambda g:(-sign*gene_means.loc[g],g))[:math.ceil(fraction*len(genes))])
        selected.append(dict(wid=wid,title=paths[wid][0],full=genes,drivers=drivers,sign=sign,mean=mean))
        if len(selected)==max_paths: break
    union=set().union(*(p['drivers'] for p in selected))
    for p in selected: p['reserve']=p['full']-union
    retained=[p for p in selected if len(p['reserve'])>=10]
    assert all(not(p['reserve']&union) for p in retained)
    report['selected']=report.pathway.isin([p['wid'] for p in selected])
    report['retained']=report.pathway.isin([p['wid'] for p in retained])
    return retained,selected,union,report

def scores(ranked,panel,kind):
    return pd.DataFrame([p['sign']*ranked.loc[sorted(p[kind])].mean(axis=0).to_numpy() for p in panel],index=[p['wid'] for p in panel],columns=ranked.columns)

def contrast(x,y):
    a=np.asarray(x); b=np.asarray(y)
    test=stats.ttest_ind(a,b,equal_var=False)
    ci=test.confidence_interval(.95)
    return dict(n_strength=len(a),n_control=len(b),strength_mean=float(a.mean()),control_mean=float(b.mean()),
      strength_sd=float(a.std(ddof=1)),control_sd=float(b.std(ddof=1)),difference=float(a.mean()-b.mean()),
      ci_low=float(ci.low),ci_high=float(ci.high),p=float(test.pvalue),welch_df=float(test.df))

def grouped(rows,a='S',b='C'):
    return rows.loc[rows.index.get_level_values('group')==a],rows.loc[rows.index.get_level_values('group')==b]

def exact_perm(a,b):
    vals=np.r_[a,b]; n=len(a); obs=abs(a.mean()-b.mean()); exceed=0; total=0
    for ix in itertools.combinations(range(len(vals)),n):
        mask=np.zeros(len(vals),bool); mask[list(ix)]=True
        exceed+=abs(vals[mask].mean()-vals[~mask].mean())>=obs-1e-12; total+=1
    return exceed/total,total

def test_panel(ranked,panel,kind='reserve',group='S'):
    composite=scores(ranked,panel,kind).mean(axis=0)
    a,b=grouped(composite,group)
    return contrast(a,b),a,b

def main():
    d,m=read_geo('GSE28422'); v,n=read_geo('GSE59088')
    dp,nd=pairs_discovery(m); vp,nv=pairs_validation(n)
    assert len(dp)>=10 and all(sum(p[0][0]==g for p in vp)>=5 for g in ('S','C','E'))
    d,qd=map_genes(d,'GPL570',[s for p in dp for s in p[1:]],True)
    v,qv=map_genes(v,'GPL6244',[s for p in vp for s in p[1:]],False)
    common=d.index.intersection(v.index).sort_values()
    assert len(common)>=5000
    qc={'discovery':qd,'validation':qv,'common_complete_genes':len(common),
        'discovery_pairs':len(dp),'discovery_incomplete_pairs':nd-len(dp),'validation_complete_triplets':len(vp),'validation_incomplete_triplets':nv-len(vp),
        'discovery_pairs_by_sex':{g:sum(p[0][0]==g for p in dp) for g in ('Male','Female')},
        'validation_pairs_by_group':{g:sum(p[0][0]==g for p in vp) for g in ('S','C','E')}}
    dump('qc.json',qc)
    d=d.loc[common]; v=v.loc[common]
    dfc=paired(d,dp,2); vfc=paired(v,vp,3); v25=paired(v,vp,2)
    dr=ranks(dfc); vr=ranks(vfc); r25=ranks(v25)
    paths=load_pathways(set(common))
    panel,selected,union,disc_report=select_panel(dr,paths)
    assert len(panel)>=10, f'NO GO: {len(panel)} reserve pathways'
    disc_report.to_csv(ROOT/'discovery_pathways.csv',index=False)
    # Freeze auditable panel membership before evaluating validation outcomes.
    frozen=pd.DataFrame([dict(pathway=p['wid'],title=p['title'],orientation=p['sign'],discovery_mean=p['mean'],retained=p in panel,
         full_genes=';'.join(sorted(p['full'])),driver_genes=';'.join(sorted(p['drivers'])),reserve_genes=';'.join(sorted(p['reserve'])),
         n_full=len(p['full']),n_driver=len(p['drivers']),n_reserve=len(p['reserve'])) for p in selected])
    frozen.to_csv(ROOT/'frozen_panel.csv',index=False)
    primary,a,b=test_panel(vr,panel)
    perm,perm_n=exact_perm(a.to_numpy(),b.to_numpy())
    primary.update(n_selected=len(selected),n_retained=len(panel),n_driver_union=len(union),n_reserve_union=len(set().union(*(p['reserve'] for p in panel))),
                   n_overlap=0,permutation_p=perm,permutation_assignments=perm_n,eligible_size_pathways=len(disc_report),total_gmt_pathways=len(paths))
    dump('primary.json',primary)
    bench=[]
    for kind in ('full','drivers','reserve'):
        result,_,_=test_panel(vr,panel,kind)
        bench.append(dict(panel=kind,**result))
    pd.DataFrame(bench).to_csv(ROOT/'benchmarks.csv',index=False)
    pathrows=[]
    sr=scores(vr,panel,'reserve')
    for p in panel:
        pa,pb=grouped(sr.loc[p['wid']]); pathrows.append(dict(pathway=p['wid'],title=p['title'],orientation=p['sign'],n_reserve=len(p['reserve']),**contrast(pa,pb)))
    pathdf=pd.DataFrame(pathrows)
    pathdf['q_bh']=bh(pathdf.p)
    pathdf.to_csv(ROOT/'validation_pathways.csv',index=False)
    sens=[]
    for label,kwargs,ranked,val,grp in [
      ('Primary',{},dr,vr,'S'),('Max 20 pathways',dict(max_paths=20),dr,vr,'S'),('Max 30 pathways',dict(max_paths=30),dr,vr,'S'),
      ('25% drivers',dict(fraction=.25),dr,vr,'S'),('50% drivers',dict(fraction=.50),dr,vr,'S'),('Jaccard ≤0.15',dict(jaccard=.15),dr,vr,'S'),
      ('Male-only discovery',{},dr.loc[:,dr.columns.get_level_values('group')=='Male'],vr,'S'),
      ('2.5 h strength vs control',{},dr,r25,'S'),('5 h endurance vs control',{},dr,vr,'E')]:
        p,_,_,_=select_panel(ranked,paths,**kwargs)
        if len(p)<5: sens.append(dict(sensitivity=label,n_pathways=len(p),status='insufficient pathways'));continue
        result,_,_=test_panel(val,p,group=grp)
        sens.append(dict(sensitivity=label,n_pathways=len(p),status='evaluated',**result))
    sdf=pd.DataFrame(sens); sdf.to_csv(ROOT/'sensitivity.csv',index=False)
    loo=[]
    for i in range(len(a)):
        loo.append(dict(omission='strength participant',index=i+1,**contrast(np.delete(a.to_numpy(),i),b)))
    for i in range(len(b)):
        loo.append(dict(omission='control participant',index=i+1,**contrast(a,np.delete(b.to_numpy(),i))))
    for i,p in enumerate(panel):
        result,_,_=test_panel(vr,[q for q in panel if q['wid']!=p['wid']])
        loo.append(dict(omission='pathway',index=p['wid'],**result))
    pd.DataFrame(loo).to_csv(ROOT/'leave_one_out.csv',index=False)
    # Aggregate EDA only. Each donor contributes one distribution summary, not individual outputs.
    groupstats=[]
    for label,fc in [('Discovery',dfc),('Strength 5 h',vfc.loc[:,vfc.columns.get_level_values('group')=='S']),('Control 5 h',vfc.loc[:,vfc.columns.get_level_values('group')=='C']),('Endurance 5 h',vfc.loc[:,vfc.columns.get_level_values('group')=='E'])]:
        groupstats.append(dict(group=label,n=fc.shape[1],mean_median_log2fc=float(fc.median().mean()),mean_iqr_log2fc=float((fc.quantile(.75)-fc.quantile(.25)).mean()),mean_median_abs_log2fc=float(fc.abs().median().mean())))
    eda=pd.DataFrame(groupstats); eda.to_csv(ROOT/'eda.csv',index=False)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
    fig,ax=plt.subplots(1,2,figsize=(10,4.3),layout='constrained')
    stages=['Mapped genes','Complete genes','Shared complete']
    ax[0].bar(np.arange(3)-.17,[qd['mapped_genes'],qd['mapped_genes']-qd['genes_with_incomplete_collapsed_values'],len(common)],.34,label='Discovery',color='#146C94')
    ax[0].bar(np.arange(3)+.17,[qv['mapped_genes'],qv['mapped_genes']-qv['genes_with_incomplete_collapsed_values'],len(common)],.34,label='Validation',color='#D98C43')
    ax[0].set_xticks(range(3),stages,rotation=15); ax[0].set_ylabel('Genes');ax[0].legend(frameon=False);ax[0].set_title('A | Annotation and coverage')
    ax[1].barh(eda.group,eda.mean_iqr_log2fc,color='#577B8B');ax[1].set_xlabel('Mean within-participant log2 change IQR');ax[1].set_title('B | Distribution of paired changes')
    fig.savefig(ROOT/'01_eda.png',dpi=180);plt.close(fig)
    grouprows=[]
    for kind in ('full','drivers','reserve'):
        comps=scores(vr,panel,kind).mean(axis=0)
        for group in ('S','C','E'):
            vals=comps.loc[comps.index.get_level_values('group')==group].to_numpy()
            mean=vals.mean(); half=stats.t.ppf(.975,len(vals)-1)*stats.sem(vals)
            grouprows.append(dict(panel=kind,group=group,n=len(vals),mean=mean,sd=vals.std(ddof=1),ci_low=mean-half,ci_high=mean+half))
    groups=pd.DataFrame(grouprows)
    groups.to_csv(ROOT/'group_means.csv',index=False)
    fig,(ax,ax2)=plt.subplots(1,2,figsize=(12,4.6),layout='constrained',gridspec_kw={'width_ratios':[1.4,1]})
    for i,row in enumerate(bench):
        ax.errorbar(row['difference'],i,xerr=[[row['difference']-row['ci_low']],[row['ci_high']-row['difference']]],fmt='o',color='#146C94' if row['panel']=='reserve' else '#657B83',capsize=4)
    ax.set_yticks(range(3),['Full pathways','Driver genes','Disjoint reserve (primary)']);ax.axvline(0,c='#999',ls='--')
    ax.set_xlabel('Strength minus control | mean oriented rank score (95% CI)');ax.set_title('Cross-design external transfer after training + final bout')
    r=groups[groups.panel=='reserve']
    ax2.errorbar(range(len(r)),r['mean'],yerr=[r['mean']-r.ci_low,r.ci_high-r['mean']],fmt='o',color='#146C94',capsize=4)
    ax2.set_xticks(range(len(r)),['Strength','Control','Endurance'])
    ax2.axhline(0,c='#999',ls='--');ax2.set_ylabel('Oriented reserve score (95% group CI)');ax2.set_title('Reserve score by group')
    fig.savefig(ROOT/'02_primary.png',dpi=180);plt.close(fig)
    plot=sdf[sdf.status=='evaluated'].iloc[::-1];fig,ax=plt.subplots(figsize=(9,5.6),layout='constrained')
    ax.errorbar(plot.difference,range(len(plot)),xerr=[plot.difference-plot.ci_low,plot.ci_high-plot.difference],fmt='o',color='#146C94',capsize=3)
    ax.set_yticks(range(len(plot)),plot.sensitivity);ax.axvline(0,c='#999',ls='--');ax.set_xlabel('Difference in oriented reserve score (95% Welch CI)')
    ax.set_title('Prespecified sensitivity checks (exploratory except primary)')
    fig.savefig(ROOT/'03_sensitivity.png',dpi=180);plt.close(fig)
    print(json.dumps({'qc':qc,'primary':primary},indent=2))
if __name__=='__main__': main()
