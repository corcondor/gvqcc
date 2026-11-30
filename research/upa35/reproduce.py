"""Hash-check upstream, generate byte-identical KMB, and make test inputs."""
from pathlib import Path
import hashlib,json,subprocess,sys,zipfile
import zstandard as zstd

def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

root=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve();out.mkdir(parents=True,exist_ok=True)
up=root/'upstream'
for line in (up/'SHA256SUMS').read_text().splitlines():
    h,n=line.split();assert sha(up/n)==h,n
for source,name in [(up/'unified.cpp','unified'),(root/'extended.cpp','extended'),(root/'captured.cpp','captured')]:
    subprocess.run(['g++','-O3','-std=c++17',str(source),'-o',str(out/name)],check=True)
with (out/'generation.json').open('w') as f:
    subprocess.run([str(out/'unified'),'generate',str(out/'phase863.kmb')],stdout=f,check=True)
assert sha(out/'phase863.kmb')=='26c4f50566f9c6561b313017c49ddce6b7ea759696a890022f1df545daf7e3cc'
# Compare every byte against the archived circuit without holding a second tape.
with (up/'phase863.kmb.zst').open('rb') as compressed,(out/'phase863.kmb').open('rb') as raw:
    with zstd.ZstdDecompressor().stream_reader(compressed) as decoded:
        while True:
            a=decoded.read(1<<20);b=raw.read(len(a) or 1)
            assert a==b
            if not a:break
for executable,args,receipt in [('unified',['cases',str(out/'original.bin')],'chart_original.json'),
                               ('extended',[str(out/'extended.bin')],'chart_extended.json')]:
    with (out/receipt).open('w') as f:
        subprocess.run([str(out/executable),*args],stdout=f,check=True)
panels=out/'captured_panels';panels.mkdir(exist_ok=True)
manifest=json.loads((root/'fixtures/captured_manifest.json').read_text())
with zipfile.ZipFile(root/'fixtures/captured_panels.zip') as z:
    for name,h in manifest['members'].items():
        data=z.read(name);assert hashlib.sha256(data).hexdigest()==h
        (panels/name).write_bytes(data)
with (out/'chart_captured.json').open('w') as f:
    subprocess.run([str(out/'captured'),str(panels),str(out/'captured.bin')],stdout=f,check=True)
(out/'source_hashes.json').write_text(json.dumps({str(p.relative_to(root)):sha(p)
    for p in root.rglob('*') if p.is_file() and '__pycache__' not in str(p)},indent=2)+'\n')
