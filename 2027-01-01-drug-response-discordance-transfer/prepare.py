"""Read fixed XLSX files, validate identities and assemble paired response panel."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
COLS = ['DATASET','SANGER_MODEL_ID','TCGA_DESC','DRUG_NAME','PUTATIVE_TARGET','PATHWAY_NAME','MIN_CONC','MAX_CONC','AUC']
GENERIC = {'','unknown','unclassified','other','not available','no target','na','n/a','not specified','none','nan','-','not applicable','unspecified'}

def norm(s):
    return s.astype('string').str.strip().str.casefold().str.replace(r'\s+', ' ', regex=True)

def read_screen(i):
    p = DATA/f'GDSC{i}_fitted_dose_response_24Jul22.xlsx'
    wb = load_workbook(p, read_only=True, data_only=True)
    ws=wb.active
    ws.reset_dimensions()  # Source XLSX dimensions are incorrectly A1:A1.
    rows=iter(ws.values)
    header=next(rows)
    ix=[header.index(c) for c in COLS]
    df=pd.DataFrame.from_records((tuple(row[j] if j<len(row) else None for j in ix) for row in rows), columns=COLS)
    wb.close()
    if set(df.DATASET.dropna()) != {f'GDSC{i}'}:
        raise ValueError('Screen mismatch')
    return df.drop(columns='DATASET')

def clean(first, second):
    frames=[]; qc={}
    for i,raw in enumerate((first,second), 1):
        d=raw.copy().rename(columns=dict(zip(COLS[1:],['model','lineage','drug','target','pathway','low','high','auc'])))
        for c in ['drug','target','pathway','lineage']:
            d[c]=norm(d[c]).mask(lambda s:s.isin(GENERIC))
        d['model']=d.model.astype('string').str.strip().replace('',pd.NA)
        for c in ['auc','low','high']:
            d[c]=pd.to_numeric(d[c],errors='coerce')
        rows=len(d); invalid_auc=~(np.isfinite(d.auc)&d.auc.between(0,1))
        # Annotation ambiguities are assessed across ALL rows, before AUC filtering.
        d['invalid_auc']=invalid_auc
        d['screen']=i
        frames.append(d)
        qc[f'GDSC{i}']={'raw_rows':rows, 'distinct_model_ids':int(d.model.nunique()), 'distinct_names':int(d.drug.nunique()),
             'invalid_auc_rows':int(invalid_auc.sum()), 'missing_id_rows':int(d[['model','drug']].isna().any(axis=1).sum()),
             'missing_target_or_pathway_rows':int(d[['target','pathway']].isna().any(axis=1).sum()),
             'missing_lineage_rows':int(d.lineage.isna().sum())}
    allrows=pd.concat(frames,ignore_index=True)
    def consistent(key,fields):
        tmp=allrows.dropna(subset=[key]).groupby(key,sort=False)
        ok=tmp.screen.nunique().eq(2)
        for f in fields:
            ok &= tmp[f].nunique(dropna=False).eq(1) & tmp[f].count().eq(tmp.size())
        return ok[ok].index
    drugs=consistent('drug',['target','pathway'])
    models=consistent('model',['lineage'])
    qc['cross_screen']={'consistent_names':len(drugs),'consistent_models':len(models)}
    cleaned=[]
    for i,d in enumerate(frames,1):
        mask=d.drug.isin(drugs)&d.model.isin(models)
        s=d.loc[mask & ~d.invalid_auc].copy()
        s[['low','high']]=s[['low','high']].where(np.isfinite(s[['low','high']]) & s[['low','high']].gt(0))
        # Invalid/inverted dose bounds not used by primary; sensitivity excludes.
        bad_bounds=s.low.gt(s.high)
        s.loc[bad_bounds,['low','high']]=np.nan
        g=s.groupby(['model','drug','lineage','target','pathway'],as_index=False,observed=True).agg(
            auc=('auc','median'),low=('low','median'),high=('high','median'),rep=('auc','size'))
        qc[f'GDSC{i}'].update({'rows_consistent_identity':int(mask.sum()),'usable_rows':len(s),
          'unique_usable_model_drugs':len(g),'duplicate_model_drugs':int(g.rep.gt(1).sum()),
          'missing_or_invalid_dose_bounds_rows':int(s[['low','high']].isna().any(axis=1).sum())})
        cleaned.append(g)
    keys=['model','drug','lineage','target','pathway']
    panel=cleaned[0].merge(cleaned[1],on=keys,how='inner',suffixes=('1','2'),validate='one_to_one')
    qc['cross_screen'].update({'paired_model_drugs':len(panel),'paired_models':int(panel.model.nunique()),
        'paired_drugs':int(panel.drug.nunique()),'paired_lineages':int(panel.lineage.nunique()),
        'paired_targets':int(panel.target.nunique())})
    return panel,qc

def main():
    p,qc=clean(read_screen(1),read_screen(2))
    p.to_pickle(DATA/'paired_local.pkl')
    (DATA/'qc_local.json').write_text(json.dumps(qc,indent=2)+'\n')
    print(json.dumps(qc,indent=2))

if __name__=='__main__':
    main()
