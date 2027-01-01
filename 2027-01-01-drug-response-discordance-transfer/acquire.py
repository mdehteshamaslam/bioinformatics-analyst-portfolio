"""Download the two fixed-release files directly from their source; never commit raw data."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib, json, urllib.request

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
BASE = "https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/"
NAMES = [f"GDSC{i}_fitted_dose_response_24Jul22.xlsx" for i in (1, 2)]

def fetch(name):
    p = DATA / name
    url = BASE + name
    if not p.exists():
        temp = p.with_suffix(".part")
        with urllib.request.urlopen(url, timeout=120) as response, temp.open("wb") as f:
            while chunk := response.read(1024 * 1024):
                f.write(chunk)
        temp.replace(p)
    with p.open("rb") as f:
        if f.read(2) != b"PK":
            raise ValueError(f"Not XLSX: {p}")
        f.seek(0)
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    return {"file": name, "url": url, "bytes": p.stat().st_size,
            "sha256": digest, "verified_utc": datetime.now(timezone.utc).isoformat()}

def main():
    DATA.mkdir(exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        entries = list(pool.map(fetch, NAMES))
    (DATA/"provenance.json").write_text(json.dumps(entries, indent=2)+"\n")
    print(json.dumps(entries, indent=2))

if __name__ == "__main__":
    main()
