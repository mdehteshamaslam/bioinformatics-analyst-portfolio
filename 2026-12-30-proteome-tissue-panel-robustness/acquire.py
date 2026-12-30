"""Acquire published tissue-level quantities only, and record snapshot hashes."""
from pathlib import Path
import urllib.request, hashlib, json, datetime, zipfile, concurrent.futures
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
SOURCES={
 'wang_ev1.zip':('PXD010154','https://static-content.springer.com/esm/art%3A10.15252%2Fmsb.20188503/MediaObjects/44320_2019_BFMSB188503_MOESM3_ESM.zip'),
 'hpa_ms.zip':('PXD074522; HPA v26.0','https://www.proteinatlas.org/download/tsv/ms_tissue.tsv.zip')
}
def get(item):
    name,(accession,url)=item
    path=DATA/name
    req=urllib.request.Request(url,headers={'User-Agent':'Python public research data retrieval'})
    with urllib.request.urlopen(req,timeout=120) as resp:
        data=resp.read()
        actual=resp.geturl()
        headers={k:resp.headers.get(k) for k in ['Content-Type','Last-Modified','ETag','Content-Length']}
    if not zipfile.is_zipfile(__import__('io').BytesIO(data)):
        raise ValueError(f'{name}: expected ZIP data')
    path.write_bytes(data)
    with zipfile.ZipFile(path) as z:
        members=[{'name':i.filename,'size':i.file_size} for i in z.infolist()]
        assert z.testzip() is None
    out={'name':name,'source_accession':accession,'url':url,'retrieved_url':actual,
         'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'headers':headers,'members':members}
    print(name,len(data),out['sha256'],members,flush=True)
    return out
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        results=list(pool.map(get,SOURCES.items()))
    (ROOT/'provenance.json').write_text(json.dumps(results,indent=2)+'\n')
