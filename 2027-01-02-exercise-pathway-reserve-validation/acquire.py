"""Download public source files; do not redistribute raw inputs."""
import concurrent.futures, hashlib, json, pathlib, urllib.request, datetime
ROOT = pathlib.Path(__file__).resolve().parent
RAW = ROOT / 'raw'
SOURCES = {
'GSE28422.txt.gz': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28422/matrix/GSE28422_series_matrix.txt.gz',
'GSE59088.txt.gz': 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE59nnn/GSE59088/matrix/GSE59088_series_matrix.txt.gz',
'GPL570.annot.gz': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz',
'GPL6244.annot.gz': 'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz',
'pathways.gmt': 'https://data.wikipathways.org/20261210/gmt/wikipathways-20261210-gmt-Homo_sapiens.gmt',
}
def get(item):
    filename,url=item; path=RAW/filename
    if not path.exists():
        tmp=path.with_suffix(path.suffix+'.part')
        with urllib.request.urlopen(url, timeout=180) as response, tmp.open('wb') as out:
            while chunk:=response.read(1<<20): out.write(chunk)
        tmp.replace(path)
    sha=hashlib.file_digest(path.open('rb'),'sha256').hexdigest()
    print(filename,path.stat().st_size,sha,flush=True)
    return filename,dict(url=url,bytes=path.stat().st_size,sha256=sha)
if __name__=='__main__':
    RAW.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        records=dict(ex.map(get,SOURCES.items()))
    (ROOT/'provenance.json').write_text(json.dumps({'verified_at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'inputs':records},indent=2)+'\n')
