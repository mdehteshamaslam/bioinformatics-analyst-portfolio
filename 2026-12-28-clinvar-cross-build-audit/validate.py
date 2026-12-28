"""Independent Pandas join algorithm on chr22, both directions, with all target rs candidates.
Uses the same cleaned archive inputs; not an independent external reference dataset.
"""
from pathlib import Path
import json
import duckdb
import pandas as pd
ROOT=Path(__file__).resolve().parent
METHODS=('naive_rs','unique_rs','unique_rs_alleles')
METRICS=('returned','correct','wrong','discordant','opposite','unknown_alt','multiple','abstain')
def validate():
    exp=pd.read_csv(ROOT/'strata.csv')
    conn=duckdb.connect(str(ROOT/'data/benchmark.duckdb'), read_only=True)
    results=[]
    for s,t in [('b37','b38'),('b38','b37')]:
        src=conn.execute(f'SELECT * FROM {s} WHERE chr=22').df()
        truth=conn.execute(f"SELECT vid,aid,chr,cls FROM {t} WHERE chr=22").df()
        cohort=src[src.cls.isin(['B','P','U'])].merge(truth,on=['vid','aid','chr','cls'],validate='one_to_one')
        tgt=conn.execute(f'SELECT vid,aid,chr,ref,alt,rs,cls FROM {t} WHERE rs IN (SELECT rs FROM {s} WHERE chr=22 AND rs IS NOT NULL)').df()
        cand=cohort[cohort.rs.notna()].merge(tgt[tgt.rs.notna()],on='rs',suffixes=('_s','_t'),how='inner')
        cand['correct']=(cand.vid_s==cand.vid_t)&(cand.aid_s==cand.aid_t)
        cand['wrong']=~cand.correct
        cand['discordant']=cand.wrong & cand.cls_t.isin(['B','P','U']) & (cand.cls_s!=cand.cls_t)
        cand['opposite']=cand.wrong & (((cand.cls_s=='B')&(cand.cls_t=='P'))|((cand.cls_s=='P')&(cand.cls_t=='B')))
        cand['unknown_alt']=cand.wrong & (cand.cls_t=='O')
        guard=cand[(cand.chr_s==cand.chr_t)&(cand.ref_s==cand.ref_t)&(cand.alt_s==cand.alt_t)]
        for m,subset in zip(METHODS,(cand,cand,guard)):
            groups=subset.groupby('vid_s')
            sizes=groups.size()
            allowed=sizes.index if m=='naive_rs' else sizes[sizes==1].index
            accepted=subset[subset.vid_s.isin(allowed)]
            result={'direction':s[1:]+'->'+t[1:],'chromosome':22,'method':m,'n':len(cohort)}
            result['returned']=len(allowed)
            result['abstain']=len(cohort)-len(allowed)
            result['multiple']=int((sizes>1).sum())
            for k in ('correct','wrong','discordant','opposite','unknown_alt'):
                result[k]=accepted.loc[accepted[k],'vid_s'].nunique()
            target=exp[(exp.direction==result['direction'])&(exp.chr==22)]
            assert result['n']==target.n.sum()
            for k in METRICS:
                assert result[k]==target[f'{m}_{k}'].sum(),(m,k,result[k],target[f'{m}_{k}'].sum())
            result['exact_agreement']=True
            results.append(result)
    conn.close()
    (ROOT/'validation.json').write_text(json.dumps(results,indent=2)+'\n')
    print('Independent pandas implementation agrees on all metrics in chr22, both directions.')
    print(pd.DataFrame(results).to_string(index=False))
if __name__=='__main__':validate()
