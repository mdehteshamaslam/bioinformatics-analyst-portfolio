"""ClinVar assembly-linkage benchmark. No individual records exported.
Run acquire.py first. Rebuild scratch DuckDB from dated VCFs, output aggregate data only.
"""
from pathlib import Path
import hashlib, gzip, json
import duckdb
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
METHODS=('naive_rs','unique_rs','unique_rs_alleles')
METRICS=('returned','correct','wrong','discordant','opposite','unknown_alt','multiple','abstain')
SEED=20261228

def extract_sql(field):
    return "regexp_extract(info, '(?:^|;)"+field+"=([^;]*)', 1)"

def class_sql(sig='sig'):
    return f"""CASE
    WHEN regexp_full_match({sig}, '(Benign|Likely_benign)([/|](Benign|Likely_benign))*') THEN 'B'
    WHEN regexp_full_match({sig}, '(Pathogenic|Likely_pathogenic)([/|](Pathogenic|Likely_pathogenic))*') THEN 'P'
    WHEN {sig}='Uncertain_significance' THEN 'U'
    ELSE 'O' END"""

def scalar(conn,q): return conn.execute(q).fetchone()[0]

def load_build(conn,build):
    tab='b'+build[-2:]
    p=DATA/f'{build}.vcf.gz'
    headers=[]
    with gzip.open(p,'rt') as f:
        for line in f:
            if not line.startswith('#'): break
            headers.append(line.strip())
    assert f'##reference={build}' in headers and '##fileDate=2026-12-15' in headers
    assert headers[-1]=='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
    for tag in ('ALLELEID','CLNSIG','RS','CLNREVSTAT'):
        assert any(x.startswith(f'##INFO=<ID={tag},') for x in headers)
    conn.execute(f"""CREATE OR REPLACE TABLE {tab}_parsed AS
        SELECT try_cast(chrom AS INT) AS chr, try_cast(pos AS BIGINT) AS pos,
          try_cast(id AS BIGINT) AS vid, try_cast({extract_sql('ALLELEID')} AS BIGINT) AS aid,
          upper(ref) AS ref, upper(alt) AS alt, {extract_sql('RS')} AS rsraw,
          {extract_sql('CLNSIG')} AS sig, {extract_sql('CLNREVSTAT')} AS review
        FROM read_csv(?, delim='\t', header=false, comment='#', quote='', escape='',
         compression='gzip', max_line_size=4194304, buffer_size=16777216, auto_detect=false,
         columns={{'chrom':'VARCHAR','pos':'VARCHAR','id':'VARCHAR','ref':'VARCHAR','alt':'VARCHAR',
         'qual':'VARCHAR','filter':'VARCHAR','info':'VARCHAR'}})""",[str(p)])
    base=f'{tab}_parsed'
    counts=conn.execute(f"""SELECT count(*) AS raw,
       count(*) FILTER(WHERE chr BETWEEN 1 AND 22) AS autosomal,
       count(*) FILTER(WHERE chr BETWEEN 1 AND 22 AND pos>0 AND vid>0 AND aid>0 AND
           regexp_full_match(ref,'[ACGT]+') AND regexp_full_match(alt,'[ACGT]+') AND ref<>alt) AS valid
       FROM {base}""").fetchone()
    # Collapse identical projected records, before excluding remaining duplicate IDs.
    conn.execute(f"""CREATE OR REPLACE TABLE {tab}_dedup AS
       SELECT DISTINCT chr,pos,vid,aid,ref,alt,rsraw,sig,review
       FROM {base} WHERE chr BETWEEN 1 AND 22 AND pos>0 AND vid>0 AND aid>0
        AND regexp_full_match(ref,'[ACGT]+') AND regexp_full_match(alt,'[ACGT]+') AND ref<>alt""")
    dedup=scalar(conn,f"SELECT count(*) FROM {tab}_dedup")
    conn.execute(f"""CREATE OR REPLACE TABLE {tab} AS
      SELECT chr,pos,vid,aid,ref,alt,
        CASE WHEN regexp_full_match(rsraw,'[0-9]+') AND try_cast(rsraw AS BIGINT)>0 THEN try_cast(rsraw AS BIGINT) END AS rs,
        CASE WHEN rsraw IS NULL OR rsraw IN ('','.','0') THEN 'missing'
             WHEN regexp_full_match(rsraw,'[0-9]+') AND try_cast(rsraw AS BIGINT)>0 THEN 'single'
             ELSE 'multiple_or_invalid' END AS rs_status,
        {class_sql()} AS cls,
        review IN ('criteria_provided,_multiple_submitters,_no_conflicts','reviewed_by_expert_panel','practice_guideline') AS highreview,
        CASE WHEN length(ref)=1 AND length(alt)=1 THEN 'SNV' WHEN length(ref)<>length(alt) THEN 'INDEL' ELSE 'MNV' END AS kind
      FROM {tab}_dedup QUALIFY count(*) OVER(PARTITION BY vid)=1""")
    n=scalar(conn,f"SELECT count(*) FROM {tab}")
    qc=dict(build=build,raw=counts[0],autosomal=counts[1],valid=counts[2],
     projected_duplicates=counts[2]-dedup,nonunique_vid_records=dedup-n,retained=n)
    print(qc,flush=True)
    conn.execute(f"DROP TABLE {base}");conn.execute(f"DROP TABLE {tab}_dedup")
    eda=conn.execute(f"""SELECT '{build}' AS build, chr,kind,cls,rs_status,coalesce(highreview,false) AS highreview,
          count(*) AS n FROM {tab} GROUP BY ALL ORDER BY chr,kind,cls,rs_status,highreview""").df()
    return qc,eda

def reference(conn,s,t):
    return conn.execute(f"""SELECT count(*) n_matched,
      count(*) FILTER(WHERE s.chr=t.chr) same_chr,
      count(*) FILTER(WHERE s.chr=t.chr AND s.cls IN ('B','P','U') AND s.cls=t.cls) eligible,
      count(*) FILTER(WHERE s.chr=t.chr AND s.cls IN ('B','P','U') AND t.cls IN ('B','P','U') AND s.cls<>t.cls) cls_disagreement
      FROM {s} s JOIN {t} t ON s.vid=t.vid AND s.aid=t.aid""").df().iloc[0].to_dict()

def benchmark(conn,s,t,return_rows=False):
    # Pair at most one source record per VID; all target candidates, even non-informative labels.
    conn.execute(f"""CREATE OR REPLACE TEMP TABLE cohort AS SELECT s.*
      FROM {s} s JOIN {t} truth ON s.vid=truth.vid AND s.aid=truth.aid
      AND s.chr=truth.chr AND s.cls=truth.cls WHERE s.cls IN ('B','P','U')""")
    same="t.vid=s.vid AND t.aid=s.aid"
    wrong=f"t.vid IS NOT NULL AND NOT ({same})"
    diff=f"{wrong} AND t.cls IN ('B','P','U') AND t.cls<>s.cls"
    opp=f"{wrong} AND ((s.cls='B' AND t.cls='P') OR (s.cls='P' AND t.cls='B'))"
    unknown=f"{wrong} AND t.cls='O'"
    guard="t.chr=s.chr AND t.ref=s.ref AND t.alt=s.alt"
    exprs=["count(t.vid) AS n",f"count(*) FILTER(WHERE {guard}) AS ng"]
    for name,expr in [('correct',same),('wrong',wrong),('discordant',diff),('opposite',opp),('unknown_alt',unknown)]:
        exprs.extend((f"count(*) FILTER(WHERE {expr}) AS {name}",f"count(*) FILTER(WHERE ({expr}) AND ({guard})) AS g_{name}"))
    conn.execute(f"""CREATE OR REPLACE TEMP TABLE candidate_counts AS SELECT s.vid,{','.join(exprs)}
         FROM cohort s LEFT JOIN {t} t ON s.rs=t.rs GROUP BY s.vid""")
    parts=[]
    for method in METHODS:
        if method=='naive_rs': allow='n>0'; prefix=''; count='n'
        elif method=='unique_rs': allow='n=1'; prefix=''; count='n'
        else: allow='ng=1'; prefix='g_'; count='ng'
        parts.extend((f"({allow})::INT AS {method}_returned",f"NOT ({allow}) AS {method}_abstain",f"({count}>1)::INT AS {method}_multiple"))
        for metric in ('correct','wrong','discordant','opposite','unknown_alt'):
            parts.append(f"(({allow}) AND {prefix}{metric}>0)::INT AS {method}_{metric}")
    conn.execute(f"""CREATE OR REPLACE TEMP TABLE scored AS
        SELECT s.vid,s.chr,s.kind,s.cls,coalesce(s.highreview,false) AS highreview,s.rs IS NOT NULL AS has_rs,{','.join(parts)}
        FROM cohort s JOIN candidate_counts c ON s.vid=c.vid""")
    if return_rows:
        return conn.execute("SELECT * FROM scored ORDER BY vid").df()
    sums=[f"SUM({m}_{k}::INT)::BIGINT AS {m}_{k}" for m in METHODS for k in METRICS]
    out=conn.execute(f"""SELECT chr,kind,cls,highreview,has_rs,count(*)::BIGINT AS n,{','.join(sums)}
          FROM scored GROUP BY ALL ORDER BY chr,kind,cls,highreview,has_rs""").df()
    assert out.n.sum()==scalar(conn,"SELECT count(*) FROM cohort")
    assert all((out[f'{m}_correct']<=out[f'{m}_returned']).all() and
               (out[f'{m}_wrong']>=out[f'{m}_discordant']).all() and
               (out[f'{m}_returned']+out[f'{m}_abstain']==out.n).all() for m in METHODS)
    assert (out['unique_rs_alleles_discordant']<=out['naive_rs_discordant']).all()
    return out

def summarize(group):
    n=int(group.n.sum())
    if not n: return []
    rows=[]
    for m in METHODS:
        row={'method':m,'n':n}
        row.update({k:int(group[f'{m}_{k}'].sum()) for k in METRICS})
        row.update({f'{k}_pct':row[k]/n*100 for k in METRICS})
        rows.append(row)
    return rows

def bootstrap(groups):
    chrom=groups.groupby('chr',as_index=False)[['n','naive_rs_discordant','unique_rs_alleles_discordant']].sum()
    a=chrom.to_numpy()[:,1:]
    rng=np.random.default_rng(SEED)
    idx=rng.integers(0,len(chrom),(2000,len(chrom)))
    sums=a[idx].sum(axis=1)
    red=(sums[:,1]-sums[:,2])*100/sums[:,0]
    return dict(chromosomes=len(chrom),replicates=2000,lo_pct_point=float(np.quantile(red,.025)),hi_pct_point=float(np.quantile(red,.975)))

def analyze():
    with open(ROOT/'provenance.json') as f: pv=json.load(f)
    for x in pv:
        p=DATA/f"{x['build']}.vcf.gz"
        with open(p,'rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==x['sha256']
    conn=duckdb.connect(str(DATA/'benchmark.duckdb'))
    conn.execute("SET threads=4");conn.execute("SET memory_limit='5GB'")
    qcs=[];edas=[]
    for build in ('GRCh37','GRCh38'):
        q,e=load_build(conn,build);qcs.append(q);edas.append(e)
    pd.DataFrame(qcs).to_csv(ROOT/'qc.csv',index=False)
    pd.concat(edas).to_csv(ROOT/'eda.csv',index=False)
    allgroups=[];allsumm=[];pairs={}
    for s,t in [('b37','b38'),('b38','b37')]:
        direction=s[1:]+'->'+t[1:]
        pairs[direction]=reference(conn,s,t)
        g=benchmark(conn,s,t)
        print(direction,pairs[direction],flush=True)
        if not len(g) or not g.n.sum(): raise RuntimeError('No reference cohort')
        g.insert(0,'direction',direction);allgroups.append(g)
        splits={'All':g,'chr1–12':g[g.chr<=12],'chr13–22':g[g.chr>=13],
          'RS-bearing':g[g.has_rs],'high review':g[g.highreview],
          **{x:g[g.kind==x] for x in ('SNV','INDEL','MNV')},
          **{f'class {x}':g[g.cls==x] for x in ('B','P','U')}}
        for name,sub in splits.items():
            for row in summarize(sub): allsumm.append({'direction':direction,'stratum':name,**row})
    conn.close()
    g=pd.concat(allgroups,ignore_index=True);g.to_csv(ROOT/'strata.csv',index=False)
    sm=pd.DataFrame(allsumm);sm.to_csv(ROOT/'metrics.csv',index=False)
    primary=g[g.direction=='37->38']
    p=sm[(sm.direction=='37->38')&(sm.stratum=='All')].set_index('method')
    summary={'reference_qc':pairs,'primary_n':int(primary.n.sum()),'primary_naive_discordant':int(p.loc['naive_rs','discordant']),
        'primary_guard_discordant':int(p.loc['unique_rs_alleles','discordant']),
        'primary_reduction_pct_point':float(p.loc['naive_rs','discordant_pct']-p.loc['unique_rs_alleles','discordant_pct']),
        'primary_recovery_cost_pct_point':float(p.loc['naive_rs','correct_pct']-p.loc['unique_rs_alleles','correct_pct']),
        'block_bootstrap':bootstrap(primary)}
    (ROOT/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda x:int(x))+'\n')
    print(json.dumps(summary,indent=2,default=lambda x:int(x)),flush=True)
if __name__=='__main__': analyze()
