"""Acquire only public somatic profile, sample linkage/types, and nominal assay metadata.
No patient clinical endpoints, germline, raw sequence, or identifiers in published outputs.
Local data/ contains pseudonymous links needed for grouping; do not distribute.
"""
import urllib.request as u, urllib.parse as p
from pathlib import Path
import json,hashlib,time,concurrent.futures
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
API='https://www.cbioportal.org/api'
STUDIES=['breast_msk_2018','brca_mbcproject_2022']
GENES={'AKT1':207,'CDH1':999,'ERBB2':2064,'ESR1':2099,'GATA3':2625,'NF1':4763,'PIK3CA':5290,'PTEN':5728,'RB1':5925,'TP53':7157}
MANIFEST=[]
def retrieve(path,filename,params=None,body=None):
    url=API+path+('?' + p.urlencode(params) if params else '')
    payload=json.dumps(body).encode() if body is not None else None
    req=u.Request(url,data=payload,headers={'User-Agent':'academic bioinformatics research; cBioPortal public API','Accept':'application/json','Content-Type':'application/json'})
    target=DATA/filename
    for attempt in range(3):
        try:
            with u.urlopen(req,timeout=90) as r:
                raw=r.read()
                obj=json.loads(raw)
                if not isinstance(obj,(list,dict)): raise ValueError('unexpected API response')
                headers={k:v for k,v in r.headers.items() if k.lower() in ('date','etag','last-modified','total-count','x-total-count')}
            target.write_bytes(raw)
            MANIFEST.append({'local_file':filename,'url':url,'method':'POST' if body is not None else 'GET','body':body,'retrieved_utc':datetime.now(timezone.utc).isoformat(),'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'response_headers':headers})
            print(filename,len(obj),len(raw),flush=True)
            return obj
        except Exception as e:
            if attempt==2: raise RuntimeError(f'failed {url}: {e}') from e
            print(f'retry {filename}: {type(e).__name__}',flush=True)
            time.sleep(1+attempt)
def study(st):
    meta=retrieve('/studies/'+st,st+'_study.json')
    assert meta['publicStudy'] and meta['studyId']==st
    prefix='/molecular-profiles/'+st+'_mutations'
    sl=st+'_sequenced'
    result={}
    jobs={
      'samples':('/studies/'+st+'/samples',{'projection':'DETAILED','pageSize':5000},None),
      'sequenced':('/sample-lists/'+sl+'/sample-ids',{'pageSize':5000},None),
      'profiles':('/studies/'+st+'/molecular-profiles',None,None),
      'paneldata':(prefix+'/gene-panel-data/fetch',{'pageSize':5000},{'sampleListId':sl}),
      'mutations':(prefix+'/mutations/fetch',{'projection':'DETAILED','pageSize':10000},{'sampleListId':sl,'entrezGeneIds':list(GENES.values())})}
    def get(pair):
        k,(path,params,body)=pair
        result[k]=retrieve(path,st+'_'+k+'.json',params,body)
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as e:list(e.map(get,jobs.items()))
    panels=sorted({x.get('genePanelId') for x in result['paneldata'] if x.get('genePanelId')})
    for panel in panels:
        retrieve('/gene-panels/'+p.quote(panel,safe=''),st+'_panel_'+panel+'.json')
    assert len(result['samples'])==meta['allSampleCount'], 'incomplete sample metadata'
    assert len(result['sequenced'])==meta['sequencedSampleCount'], 'incomplete sequenced list'
    assert len(result['mutations'])<10000, 'pagination needed'
    assert len(result['paneldata'])<5000
def main():
    DATA.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as e:list(e.map(study,STUDIES))
    # One sample-level category only; generic Sample.sampleType is misleading.
    retrieve('/studies/breast_msk_2018/clinical-data','breast_msk_2018_sample_type.json',
             {'attributeId':'SAMPLE_TYPE','clinicalDataType':'SAMPLE','projection':'DETAILED','pageSize':5000})
    # Official gene metadata; names only, not patient data.
    def get_gene(pair):
        gene,eid=pair
        return retrieve('/genes/'+str(eid),'gene_'+gene+'.json')
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as e:
        for (gene,eid),response in zip(GENES.items(),e.map(get_gene,GENES.items())):
            assert response['hugoGeneSymbol']==gene and response['entrezGeneId']==eid
    (ROOT/'provenance.json').write_text(json.dumps({'source':'cBioPortal public API; dynamic dated snapshot; no publisher checksum, local SHA256 verifies cached bytes','records':sorted(MANIFEST,key=lambda x:x['local_file'])},indent=2)+'\n')
if __name__=='__main__': main()
