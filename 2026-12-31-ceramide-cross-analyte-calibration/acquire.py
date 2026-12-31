"""Acquire publicly accessible supplemental datasets, retaining raw files locally."""
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone
from urllib.request import urlopen, Request
from concurrent.futures import ThreadPoolExecutor

BASE = 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-024-52087-x/MediaObjects/41467_2024_52087_MOESM{}_ESM.xlsx'
ROOT = Path(__file__).resolve().parent
def acquire(i):
    name = f'41467_2024_52087_MOESM{i}_ESM.xlsx'
    url = BASE.format(i)
    with urlopen(Request(url, headers={'User-Agent': 'Reproducible academic data analysis'}), timeout=75) as resp:
        data = resp.read()
        url_final, status = resp.geturl(), resp.status
    if not data.startswith(b'PK'):
        raise ValueError(f'{name}: response not XLSX')
    path = ROOT / 'data' / name
    path.write_bytes(data)
    item = dict(name=name, requested_url=url, final_url=url_final, status=status, bytes=len(data),
                sha256=hashlib.sha256(data).hexdigest(), retrieved_utc=datetime.now(timezone.utc).isoformat())
    print(json.dumps(item), flush=True)
    return item
if __name__ == '__main__':
    (ROOT / 'data').mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=3) as e:
        records = list(e.map(acquire, [3,4,5]))
    (ROOT / 'provenance.json').write_text(json.dumps({'doi':'10.1038/s41467-024-52087-x','files':records}, indent=2)+'\n')
