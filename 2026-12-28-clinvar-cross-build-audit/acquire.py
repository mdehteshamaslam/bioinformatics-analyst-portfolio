"""Fetch archived, dated ClinVar VCFs; verify publisher MD5 and compute SHA256."""
from pathlib import Path
import concurrent.futures, hashlib, json, re, subprocess
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
RELEASE='20261215'
def hashfile(path, alg):
    h=hashlib.new(alg)
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
    return h.hexdigest()
def download(build):
    url=f'https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_{build}/archive_2.0/2026/clinvar_{RELEASE}.vcf.gz'
    dest=DATA/f'{build}.vcf.gz'
    md5file=DATA/f'{build}.md5'
    subprocess.run(['curl','--fail','--location','--retry','2','--max-time','180','--silent','--show-error',url+'.md5','-o',str(md5file)],check=True)
    expected=re.search(r'\b[0-9a-fA-F]{32}\b',md5file.read_text()).group().lower()
    if not dest.exists() or hashfile(dest,'md5')!=expected:
        tmp=dest.with_suffix('.part')
        subprocess.run(['curl','--fail','--location','--retry','2','--max-time','300','--silent','--show-error',url,'-o',str(tmp)],check=True)
        if hashfile(tmp,'md5')!=expected: raise ValueError(f'MD5 mismatch: {build}')
        tmp.replace(dest)
    md5=hashfile(dest,'md5')
    out=dict(build=build,release=RELEASE,url=url,md5=md5,sha256=hashfile(dest,'sha256'),bytes=dest.stat().st_size,verification_utc=datetime.now(timezone.utc).isoformat())
    print(out,flush=True);return out
if __name__=='__main__':
    DATA.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        info=list(pool.map(download,['GRCh37','GRCh38']))
    (ROOT/'provenance.json').write_text(json.dumps(info,indent=2)+'\n')
