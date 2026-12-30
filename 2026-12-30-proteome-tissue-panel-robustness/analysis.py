"""Finite-reference proteomics comparator-omission benchmark.

All comparisons are on identical completely detected Ensembl gene IDs and
anatomically matched tissue columns. No individual-level data are loaded.
"""
from pathlib import Path
from itertools import combinations,product
import hashlib, json, zipfile, io, re
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
GI=('colon','duodenum','stomach')
OTHER=('heart','kidney','liver','lung','lymph node','ovary','pancreas','salivary gland','spleen','fallopian tube')
TISSUES=GI+OTHER
CONTROLS=list(combinations(OTHER,2))
SEED=20261230

def strip_id(s):
    return s.astype('string').str.strip().str.replace(r'\.\d+$','',regex=True)

def numeric_positive(frame):
    x=frame.apply(pd.to_numeric,errors='coerce')
    return x.where(np.isfinite(x)&(x>0))

def verific():
    for d in json.loads((ROOT/'provenance.json').read_text()):
        p=DATA/d['name']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==d['sha256'],f'Input snapshot mismatch: {p.name}'

def load_matrices():
    verific()
    qc=[]
    wcols=['Gene ID','Gene name']+[x.title() for x in TISSUES]
    # Excel capitalization uses initial caps only (e.g. "Fallopian tube").
    wcols=['Gene ID','Gene name']+[x.capitalize() for x in TISSUES]
    with zipfile.ZipFile(DATA/'wang_ev1.zip') as z:
        w=pd.read_excel(io.BytesIO(z.read('Table_EV1.xlsx')),sheet_name='C. Genes',usecols=wcols,engine='openpyxl')
    w=w.rename(columns={'Gene ID':'gene','Gene name':'symbol',**{x.capitalize():x for x in TISSUES}})
    w['gene']=strip_id(w['gene'])
    raw_w=len(w)
    wvalid=w['gene'].str.fullmatch(r'ENSG\d{11}',na=False)
    w=w.loc[wvalid].copy()
    wdup=w['gene'].duplicated(keep=False)
    w=w.loc[~wdup].set_index('gene')
    wnames=w['symbol'].copy()
    wm=numeric_positive(w[list(TISSUES)])
    qc.append(dict(atlas='Wang 2019',raw_rows=raw_w,invalid_id_rows=int((~wvalid).sum()),duplicate_rows=int(wdup.sum()),unique_genes=len(wm),valid_positive_cells=int(wm.notna().sum().sum()),missing_cells=int(wm.isna().sum().sum()),complete_genes=int(wm.notna().all(axis=1).sum())))
    with zipfile.ZipFile(DATA/'hpa_ms.zip') as z:
        h=pd.read_csv(z.open('ms_tissue.tsv'),sep='\t',dtype={'Gene':'string','Gene name':'string','Tissue':'string'})
    h=h.rename(columns={'Gene':'gene','Gene name':'symbol','Tissue':'tissue','Intensity':'value'})
    assert set(h.columns)=={'gene','symbol','tissue','value'}
    h['gene']=strip_id(h['gene'])
    h['tissue']=h['tissue'].str.strip().str.lower().replace({'heart muscle':'heart'})
    assert set(TISSUES).issubset(set(h.tissue)), 'Required HPA tissues missing'
    h=h[h.tissue.isin(TISSUES)].copy()
    raw_h=len(h)
    hvalid=h['gene'].str.fullmatch(r'ENSG\d{11}',na=False)
    h=h.loc[hvalid].copy()
    hdup=h.duplicated(['gene','tissue'],keep=False)
    bad=set(h.loc[hdup,'gene'])
    h=h.loc[~h.gene.isin(bad)].copy()
    # Ensembl ID remains mapping authority. Within-source symbol ambiguity excluded.
    symcounts=h.groupby('gene')['symbol'].nunique(dropna=True)
    symbad=set(symcounts[symcounts>1].index)
    h=h.loc[~h.gene.isin(symbad)].copy()
    hnames=h.drop_duplicates('gene').set_index('gene')['symbol']
    hm=numeric_positive(h.pivot(index='gene',columns='tissue',values='value').reindex(columns=TISSUES))
    qc.append(dict(atlas='MannLab HPA v26',raw_rows=raw_h,invalid_id_rows=int((~hvalid).sum()),duplicate_rows=int(hdup.sum()),ambiguous_symbol_genes=len(symbad),unique_genes=len(hm),valid_positive_cells=int(hm.notna().sum().sum()),missing_cells=int(hm.isna().sum().sum()),complete_genes=int(hm.notna().all(axis=1).sum())))
    matched=wm.index.intersection(hm.index).sort_values()
    w_all=wm.loc[matched];h_all=hm.loc[matched]
    complete=w_all.notna().all(axis=1)&h_all.notna().all(axis=1)
    genes=matched[complete]
    if len(genes)<1000: raise RuntimeError(f'No-go: only {len(genes)} complete genes')
    coverage=[]
    for t in TISSUES:
        coverage.append({'tissue':t,'wang_positive':int(wm[t].notna().sum()),'hpa_positive':int(hm[t].notna().sum()),'matched_positive_both':int((w_all[t].notna()&h_all[t].notna()).sum()),'matched_genes':len(matched),'complete_both':len(genes)})
    mapping={'matched_ids':len(matched),'complete_both':len(genes),'incomplete_matched':int((~complete).sum()),'wang_only_ids':len(wm.index.difference(hm.index)),'hpa_only_ids':len(hm.index.difference(wm.index)),'matched_symbol_disagreements':int((wnames.loc[matched].fillna('').astype(str)!=hnames.loc[matched].fillna('').astype(str)).sum())}
    names=hnames.loc[genes].fillna('')
    return np.log2(wm.loc[genes].to_numpy(float)),np.log2(hm.loc[genes].to_numpy(float)),genes,names,pd.DataFrame(qc),pd.DataFrame(coverage),mapping

def margins(x,t,omit=()):
    indices=[TISSUES.index(c) for c in TISSUES if c!=t and c not in omit]
    assert indices and t not in omit
    return x[:,TISSUES.index(t)]-np.max(x[:,indices],axis=1)

def new_calls(base, reduced, threshold):
    if np.any(reduced<base-1e-10):raise AssertionError('Removal must not decrease margin')
    return (base<threshold)&(reduced>=threshold)

def brute(x,row,t,omit,threshold):
    # Independent predicate, without maxima or direct margin comparisons.
    i=TISSUES.index(t);target=x[row,i]
    blockers={c for j,c in enumerate(TISSUES) if c!=t and x[row,j]>target-threshold}
    return bool(blockers) and blockers.issubset(set(omit))

def safe_frac(a,b): return float(a/b) if b else None

def run_pair(w,h,genes,symbols,threshold=2.,mode='primary',check=False):
    rows=[]; hits=[]; gene_dif=[]; control_counts=[]; target_counts=[]; checks=0; exhaustive_checks=0
    n=len(genes)
    sampled=np.unique(np.linspace(0,n-1,min(n,100),dtype=int))
    for t in GI:
        wb=margins(w,t);hb=margins(h,t)
        targeted=tuple(v for v in GI if v!=t)
        congenes=[]; ctr=[]; targetgenes=None; tcount=0
        for omit in [targeted]+CONTROLS:
            kind='GI removal' if omit==targeted else 'control'
            wr=margins(w,t,omit);hr=margins(h,t,omit)
            nw=new_calls(wb,wr,threshold);nh=new_calls(hb,hr,threshold)
            both=nw&nh
            if check:
                # Independent all-gene blocker-set logic. A new call requires >=1
                # blocker in full panel and all blockers in the omitted pair.
                j=TISSUES.index(t)
                allowed=np.array([c not in omit and c!=t for c in TISSUES])
                for xx,computed in [(w,nw),(h,nh)]:
                    blockers=xx>xx[:,[j]]-threshold
                    blockers[:,j]=False
                    alternate=blockers.any(axis=1)&~blockers[:,allowed].any(axis=1)
                    assert np.array_equal(computed,alternate)
                    exhaustive_checks+=len(computed)
                for i in sampled:
                    assert nw[i]==brute(w,i,t,omit,threshold) and nh[i]==brute(h,i,t,omit,threshold),(t,omit,i)
                    checks+=2
            row={'mode':mode,'log2_threshold':threshold,'target':t,'panel':kind,
                 'omit_1':omit[0],'omit_2':omit[1],'genes':n,'wang_full':int((wb>=threshold).sum()),'hpa_full':int((hb>=threshold).sum()),'wang_reduced':int((wr>=threshold).sum()),'hpa_reduced':int((hr>=threshold).sum()),'wang_new':int(nw.sum()),'hpa_new':int(nh.sum()),'confirmed_new':int(both.sum()),'any_new':int((nw|nh).sum()),'confirmed_per_1000':float(1000*both.mean()),'confirmation_given_wang_new':safe_frac(both.sum(),nw.sum()),'confirmation_given_hpa_new':safe_frac(both.sum(),nh.sum())}
            rows.append(row)
            if kind=='GI removal':
                targetgenes=both.astype(float);tcount=int(both.sum())
                if mode=='primary':
                    for i in np.where(both)[0]:
                        hits.append({'gene_id':genes[i],'gene_symbol_hpa':str(symbols.iloc[i]),'target':t,'omitted_tissues':';'.join(omit),'wang_full_margin_log2':wb[i],'wang_reduced_margin_log2':wr[i],'hpa_full_margin_log2':hb[i],'hpa_reduced_margin_log2':hr[i]})
            else:
                congenes.append(both.astype(float));ctr.append(int(both.sum()))
        gene_dif.append(targetgenes-np.mean(congenes,axis=0))
        target_counts.append(tcount);control_counts.append(ctr)
    diffgene=np.mean(gene_dif,axis=0)
    targeted_total=sum(target_counts);control_mean=sum(np.mean(c) for c in control_counts)
    # Every joint choice of two non-luminal comparators for each fixed target.
    joint=np.array(control_counts[0])[:,None,None]+np.array(control_counts[1])[None,:,None]+np.array(control_counts[2])[None,None,:]
    joint=joint.reshape(-1)
    effect=float(1000*diffgene.mean())
    assert np.isclose(effect,1000*(targeted_total-control_mean)/(len(GI)*n))
    rng=np.random.default_rng(SEED)
    boots=np.empty(2000)
    for j in range(2000):
        boots[j]=1000*np.mean(diffgene[rng.integers(0,n,size=n)])
    lo,hi=np.percentile(boots,[2.5,97.5])
    summ={'mode':mode,'log2_threshold':threshold,'genes':n,'target_gene_units':n*3,'targeted_confirmed_count':int(targeted_total),'mean_control_count':float(control_mean),
          'targeted_per_1000':1000*targeted_total/(3*n),'control_per_1000':1000*control_mean/(3*n),'difference_per_1000':effect,
          'gene_bootstrap_low':float(lo),'gene_bootstrap_high':float(hi),'bootstrap_replicates':2000,
          'joint_control_panels':int(joint.size),'control_min_count':int(joint.min()),'control_max_count':int(joint.max()),'control_tail_fraction_ge_targeted':float(np.mean(joint>=targeted_total)),
          'verification_indicators':checks,'exhaustive_blocker_indicators':exhaustive_checks,'direction_supported_descriptively':bool(effect>0)}
    jd=pd.DataFrame({'joint_confirmed_count':joint}).value_counts().rename('joint_panel_count').reset_index().sort_values('joint_confirmed_count')
    jd['mode']=mode
    return pd.DataFrame(rows),pd.DataFrame(hits,columns=['gene_id','gene_symbol_hpa','target','omitted_tissues','wang_full_margin_log2','wang_reduced_margin_log2','hpa_full_margin_log2','hpa_reduced_margin_log2']),summ,jd

def main():
    w,h,genes,names,qc,coverage,mapping=load_matrices()
    print(qc.to_string(index=False));print('Mapping',mapping);print(coverage.to_string(index=False))
    qc.to_csv(ROOT/'qc.csv',index=False);coverage.to_csv(ROOT/'coverage.csv',index=False)
    modes=[(w,h,2.,'primary'),(w,h,1.,'2-fold'),(w,h,3.,'8-fold'),(w-np.median(w,axis=0),h-np.median(h,axis=0),2.,'tissue median centered')]
    panels=[];summary=[];distributions=[]
    for ww,hh,th,mode in modes:
        p,hit,s,jd=run_pair(ww,hh,genes,names,th,mode,check=mode=='primary')
        panels.append(p);summary.append(s);distributions.append(jd)
        if mode=='primary':hit.to_csv(ROOT/'confirmed_targeted_genes.csv',index=False)
        print(json.dumps(s,indent=2))
    pd.concat(panels,ignore_index=True).to_csv(ROOT/'panels.csv',index=False)
    pd.concat(distributions,ignore_index=True).to_csv(ROOT/'control_distribution.csv',index=False)
    pd.DataFrame(summary).to_csv(ROOT/'summary.csv',index=False)
    # Gene-pair atlas description, not population inference.
    corr=[]
    for t in TISSUES:
        i=TISSUES.index(t)
        corr.append({'tissue':t,'spearman_across_matched_complete_genes':float(pd.Series(w[:,i]).corr(pd.Series(h[:,i]),method='spearman'))})
    pd.DataFrame(corr).to_csv(ROOT/'atlas_concordance.csv',index=False)
    (ROOT/'summary.json').write_text(json.dumps({'mapping':mapping,'primary':summary[0],'sensitivity':summary[1:]},indent=2)+'\n')
if __name__=='__main__':main()
