"""Patient-unit cross-specimen co-detection audit; aggregate outputs only."""
from pathlib import Path
from itertools import combinations
from collections import Counter, defaultdict
import json, math, hashlib
import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm
from acquire import GENES, STUDIES
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
SYMBOLS=list(GENES)
PAIR_INDEX=np.triu_indices(len(SYMBOLS),1)
PAIR_NAMES=list(combinations(SYMBOLS,2))
BASE={'missense_mutation','nonsense_mutation','frame_shift_del','frame_shift_ins','in_frame_del','in_frame_ins','splice_site','translation_start_site','nonstop_mutation'}
STRICT={'missense_mutation','nonsense_mutation','frame_shift_del','frame_shift_ins','splice_site'}
MISSING={'','unknown','__unknown__','na','n/a','none','null','not available','not reported'}
TISSUE={'primary solid tumor','metastatic','recurrent solid tumor'}
SEED=20261229
def normstr(x): return str(x or '').strip().lower()
def load(name): return json.loads((DATA/name).read_text())
def wilson(k,n):
    if n==0:return (None,None)
    z=norm.ppf(.975); ph=k/n; div=1+z*z/n
    center=(ph+z*z/(2*n))/div; rad=z*math.sqrt(ph*(1-ph)/n+z*z/(4*n*n))/div
    return max(0,center-rad),min(1,center+rad)
def patient_score(X):
    """Binary sample x gene matrix; upper triangle of observed union and within rows."""
    X=np.asarray(X,dtype=bool)
    a=X.any(axis=0); union=(a[:,None]&a[None,:])[PAIR_INDEX]
    observed=(X.astype(np.int64).T@X.astype(np.int64)>0)[PAIR_INDEX]
    assert np.all(~observed|union)
    return union,observed,union&~observed
def independent_score(X):
    """Separate set-enumeration strategy, no matrix multiplication."""
    lists=[{g for g,b in zip(SYMBOLS,row) if b} for row in X]
    allpairs=lambda genes:set(combinations(sorted(genes),2))
    u=allpairs(set().union(*lists)); observed=set().union(*(allpairs(s) for s in lists)); d=u-observed
    return tuple(np.array([p in v for p in PAIR_NAMES]) for v in (u,observed,d))
def covered_sample(st, sid, samplemap, panelmap, seq, membership, profile):
    x=samplemap[sid];p=panelmap.get(sid)
    if sid not in seq or x.get('sequenced') is not True or not p or p.get('profiled') is not True: return False
    g=p.get('genePanelId')
    if g:return membership.get(g,False)
    return st=='brca_mbcproject_2022' and 'whole-exome' in profile['description'].lower()
def qc_cohort(st):
    metadata=load(st+'_study.json');samples=load(st+'_samples.json');paneldata=load(st+'_paneldata.json');seq=load(st+'_sequenced.json');mut=load(st+'_mutations.json')
    profile=load(st+'_profiles.json'); profile=[x for x in profile if x['molecularProfileId']==st+'_mutations'][0]
    assert metadata['publicStudy'] and profile['molecularAlterationType']=='MUTATION_EXTENDED' and profile['patientLevel']==False
    assert len(samples)==metadata['allSampleCount']
    samplemap={x['sampleId']:x for x in samples};panelmap={x['sampleId']:x for x in paneldata}
    assert len(samplemap)==len(samples) and len(set(seq))==len(seq) and len(panelmap)==len(paneldata)
    assert set(seq)<=samplemap.keys() and set(panelmap)<=samplemap.keys()
    assert all(x['studyId']==st and x.get('patientId') for x in samples)
    assert all(x['studyId']==st and x['molecularProfileId']==st+'_mutations' and samplemap[x['sampleId']]['patientId']==x['patientId'] for x in paneldata)
    assert all(x['studyId']==st and samplemap[x['sampleId']]['patientId']==x['patientId'] and x['molecularProfileId']==st+'_mutations' and x['entrezGeneId'] in GENES.values() for x in mut)
    panels={}
    for f in DATA.glob(st+'_panel_*.json'):
        g=json.loads(f.read_text());panels[g['genePanelId']]={x['entrezGeneId'] for x in g['genes']}
    needed=set(GENES.values()); seq=set(seq)
    membership={s:(needed<=v) for s,v in panels.items()}
    # Source studies describe tumor tissues; sample API's generic Primary Solid Tumor label is not used to infer site.
    tissue=[x for x in samples if normstr(x.get('sampleType')) in TISSUE]
    candid=defaultdict(list)
    for x in tissue:candid[x['patientId']].append(x['sampleId'])
    if st=='breast_msk_2018':
        type_rows=load(st+'_sample_type.json')
        assert all(x['clinicalAttributeId']=='SAMPLE_TYPE' and x['sampleId'] in samplemap and x['patientId']==samplemap[x['sampleId']]['patientId'] for x in type_rows)
        types={x['sampleId']:normstr(x['value']) for x in type_rows}
        assert len(types)==len(type_rows)
    else:types={}
    def covered(sid):
        return covered_sample(st,sid,samplemap,panelmap,seq,membership,profile)
    eligible={pid:sorted(ids) for pid,ids in candid.items() if len(ids)>=2 and all(covered(s) for s in ids)}
    missing_coverage=sum(len(ids)>=2 and not all(covered(s) for s in ids) for ids in candid.values())
    accepted=defaultdict(set); strict=defaultdict(set); explicit=defaultdict(set)
    classstat=Counter(); statusstat=Counter();included_status=Counter(); exclass=exstatus=dedup=0
    id_to_gene={v:k for k,v in GENES.items()}
    for m in mut:
        t=normstr(m.get('mutationType')); status=normstr(m.get('mutationStatus'))
        classstat[t or '(missing)']+=1;statusstat[status or '(missing)']+=1
        if t not in BASE: exclass+=1;continue
        if status!='somatic' and status not in MISSING: exstatus+=1;continue
        key=m['sampleId']; gene=id_to_gene[m['entrezGeneId']]
        included_status[status or '(missing)']+=1
        if gene in accepted[key]:dedup+=1
        accepted[key].add(gene)
        if t in STRICT:strict[key].add(gene)
        if status=='somatic':explicit[key].add(gene)
    def build_matrix(ids,calls):return np.array([[g in calls.get(s,set()) for g in SYMBOLS] for s in ids],dtype=bool)
    patients=[]
    for ids in eligible.values():
        mat=build_matrix(ids,accepted); sx=build_matrix(ids,strict);ex=build_matrix(ids,explicit)
        u,o,d=patient_score(mat); other=independent_score(mat)
        assert all(np.array_equal(a,b) for a,b in zip((u,o,d),other))
        sites={types.get(s,'unknown') for s in ids}
        if sites=={'primary','metastasis'}:group='Primary + metastasis'
        elif sites=={'primary'}:group='Primary only'
        elif sites=={'metastasis'}:group='Metastasis only'
        else:group='Unknown/mixed other'
        patients.append({'biopsies':len(ids),'site_group':group,'max_genes':int(mat.sum(axis=1).max()),'X':mat,'u':u,'s':o,'d':d,
                         'strict_X':sx,'explicit_X':ex})
    eligible_ids={s for ids in eligible.values() for s in ids}
    qc={'study':st,'raw_samples':len(samples),'raw_patients':len({x['patientId'] for x in samples}),'sequenced_samples':len(seq),'tissue_samples':len(tissue),
        'nominally_joint_covered_tissue_samples':sum(covered(x['sampleId']) for x in tissue),
        'single_tissue_patients':sum(len(ids)==1 for ids in candid.values()),'candidate_repeat_patients':sum(len(ids)>=2 for ids in candid.values()),
        'repeat_excluded_coverage':missing_coverage,'eligible_repeat_patients':len(eligible),'eligible_repeat_samples':len(eligible_ids),
        'mutation_rows':len(mut),'excluded_variant_class':exclass,'excluded_status':exstatus,'duplicate_gene_sample_calls':dedup,
        'distinct_accepted_gene_sample_calls':sum(len(v) for v in accepted.values()),
        'eligible_zero_call_samples':sum(not accepted.get(s) for s in eligible_ids),'explicit_somatic_rows_after_class_filter':included_status['somatic'],
        'unknown_status_rows_after_class_filter':sum(v for k,v in included_status.items() if k!='somatic')}
    eda=[]
    for key,counter in [('sample_api_type',Counter(x.get('sampleType') or '(missing)' for x in samples)),
           ('sample_designated_type',Counter(types.values()) if types else Counter({'not available':len(samples)})),
           ('gene_panel',Counter(x.get('genePanelId') or 'WES design (no panel ID)' for x in paneldata)),
           ('mutation_class',classstat),('mutation_status',statusstat),('retained_status',included_status),
           ('eligible_specimen_count',Counter(str(p['biopsies']) for p in patients)),
           ('eligible_site_group',Counter(p['site_group'] for p in patients))]:
        for k,v in sorted(counter.items()):eda.append({'study':st,'category':key,'value':k,'n':v})
    # Overall mutation burdens: aggregated per gene, no sample IDs.
    frequencies=[]
    X=np.vstack([p['X'] for p in patients]) if patients else np.zeros((0,len(SYMBOLS)))
    for i,g in enumerate(SYMBOLS):
        v=int(X[:,i].sum()); n=len(X)
        ever=sum(bool(p['X'][:,i].any()) for p in patients)
        # No patient level records; small counts suppressed for frequencies.
        frequencies.append({'study':st,'gene':g,'eligible_samples':n,'eligible_patients':len(patients),
          'sample_detected':v if v==0 or v>=5 else None,'patient_ever_detected':ever if ever==0 or ever>=5 else None})
    return patients,qc,eda,frequencies

def summarize(st,label,patients,kind='base',bootstrap=False,primary=False):
    n=len(patients)
    row={'study':st,'subset':label,'patients':n,'suppressed':n<10}
    if n<10:return row
    triples=[(p['u'],p['s'],p['d']) if kind=='base' else patient_score(p[kind+'_X']) for p in patients]
    counts=np.asarray([[int(a.sum()) for a in t] for t in triples])
    u,s,d=counts.T
    assert np.all(u==s+d)
    k=int(np.count_nonzero(d)); hasu=int(np.count_nonzero(u));hass=int(np.count_nonzero(s))
    lo,hi=wilson(k,n)
    row.update(any_cross_only=k,incidence=k/n,wilson_low=lo,wilson_high=hi,
      any_union_pair=hasu,any_supported_pair=hass,conditional_incidence=k/hasu if hasu else None,
      union_pairs=int(u.sum()),supported_pairs=int(s.sum()),cross_only_pairs=int(d.sum()),
      weighted_unresolved_fraction=float(d.sum()/u.sum()) if u.sum() else None,mean_cross_only_pairs=float(d.mean()))
    if primary:row.update(threshold=.05,p_gt5=float(binomtest(k,n,.05,alternative='greater').pvalue))
    if bootstrap:
        rng=np.random.default_rng(SEED); idx=rng.integers(0,n,size=(5000,n)); sums=counts[idx].sum(axis=1)
        ratios=np.divide(sums[:,2],sums[:,0],out=np.full(5000,np.nan),where=sums[:,0]>0)
        row.update(bootstrap_pair_low=float(np.nanquantile(ratios,.025)) if np.isfinite(ratios).any() else None,
                 bootstrap_pair_high=float(np.nanquantile(ratios,.975)) if np.isfinite(ratios).any() else None,
                 bootstrap_reps=5000)
    return row

def pair_table(st,patients):
    u,s,d=(np.vstack([x[k] for x in patients]).sum(axis=0) for k in ('u','s','d'))
    rows=[]
    for j,(a,b) in enumerate(PAIR_NAMES):
        counts=[int(v[j]) for v in (u,s,d)]
        suppressed=any(0<x<5 for x in counts)
        rows.append({'study':st,'gene_a':a,'gene_b':b,'patients':len(patients),'suppressed':suppressed,
          'union':None if suppressed else counts[0],'same_specimen':None if suppressed else counts[1],
          'cross_only':None if suppressed else counts[2],'unresolved_fraction':None if suppressed or counts[0]==0 else counts[2]/counts[0]})
    return rows
def main():
    # Check actual downloaded bytes against recorded acquisition SHA256.
    manifest=json.loads((ROOT/'provenance.json').read_text())
    for v in manifest['records']:
        assert hashlib.sha256((DATA/v['local_file']).read_bytes()).hexdigest()==v['sha256'],v['local_file']
    qcs=[];edas=[];freqs=[];rates=[];pairrows=[];valid=[]
    for st in STUDIES:
        patients,qc,eda,freq=qc_cohort(st)
        qcs.append(qc);edas.extend(eda);freqs.extend(freq)
        print(st,'eligible repeated patients',len(patients),'specimens',qc['eligible_repeat_samples'],flush=True)
        if len(patients)<30:raise RuntimeError('NO GO: under 30 repeatedly sampled covered patients')
        rates.append(summarize(st,'All eligible',patients,bootstrap=True,primary=True))
        for name,sub in [('Exactly 2',[p for p in patients if p['biopsies']==2]),('3+ samples',[p for p in patients if p['biopsies']>=3]),
                         ('No sample >5 panel genes',[p for p in patients if p['max_genes']<=5])]:
            rates.append(summarize(st,name,sub))
        rates.append(summarize(st,'Strict variant class',patients,kind='strict'))
        if qc['explicit_somatic_rows_after_class_filter']:
            rates.append(summarize(st,'Explicit somatic status',patients,kind='explicit'))
        else:rates.append({'study':st,'subset':'Explicit somatic status unavailable','patients':len(patients),'suppressed':True})
        if st=='breast_msk_2018':
            for group in ('Primary + metastasis','Primary only','Metastasis only'):
                rates.append(summarize(st,group,[p for p in patients if p['site_group']==group]))
        pairrows.extend(pair_table(st,patients))
        valid.append({'study':st,'patients':len(patients),'matrix_vs_set_exact_agreement':True,'pair_indicators_per_patient':45,'total_indicators_checked':45*3*len(patients)})
    primary=[x for x in rates if x['subset']=='All eligible']
    pd.DataFrame(qcs).to_csv(ROOT/'qc.csv',index=False);pd.DataFrame(edas).to_csv(ROOT/'eda.csv',index=False)
    pd.DataFrame(freqs).to_csv(ROOT/'gene_frequencies.csv',index=False);pd.DataFrame(rates).to_csv(ROOT/'rates.csv',index=False);pd.DataFrame(pairrows).to_csv(ROOT/'pairs.csv',index=False)
    result={'primary':primary,'conjunctive_gt5_supported':all(x['p_gt5']<.05 for x in primary),'validation':valid,'datasets_separately_recruited_overlap_unknown':True}
    (ROOT/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
