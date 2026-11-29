"""Download every advertised artifact at the pinned heads; validate ZIP CRCs."""
import concurrent.futures as cf
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile
ROOT=Path(__file__).resolve().parent

def main():
    seen={}
    for p in (ROOT/'evidence').glob('pr*/github.json.gz'):
        data=json.loads(gzip.decompress(p.read_bytes()))
        for arts in data['artifacts'].values():
            for a in arts:seen[a['id']]=dict(a,pr=int(p.parent.name[2:]))
    def fetch(a):
        directory=ROOT/'artifacts';directory.mkdir(exist_ok=True)
        path=directory/f"{a['id']}.zip"
        if not path.exists():
            p=subprocess.run(['gh','api',f"repos/corcondor/gvqcc/actions/artifacts/{a['id']}/zip"],capture_output=True)
            if p.returncode:return dict(id=a['id'],name=a['name'],pr=a['pr'],error=p.stderr.decode()[:500])
            path.write_bytes(p.stdout)
        raw=path.read_bytes()
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert z.testzip() is None
            names=z.namelist()
        print(a['id'],a['name'],len(raw),flush=True)
        return dict(id=a['id'],name=a['name'],pr=a['pr'],sha256=hashlib.sha256(raw).hexdigest(),
                    compressed_bytes=len(raw),members=names,path=str(path.relative_to(ROOT)))
    with cf.ThreadPoolExecutor(max_workers=3) as pool:rows=list(pool.map(fetch,seen.values()))
    (ROOT/'artifact_index.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
