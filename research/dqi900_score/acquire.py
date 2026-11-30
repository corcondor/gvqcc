from pathlib import Path
import hashlib,json,sys,subprocess,zstandard
root=Path(__file__).resolve().parent;out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
m=json.loads((root/'inputs.json').read_text());source=out/'source.kmb.zst'
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
with source.open('wb') as f:
    subprocess.run(['gh','api',f"repos/corcondor/gvqcc/releases/assets/{m['source']['asset_id']}",'-H','Accept: application/octet-stream'],stdout=f,check=True)
assert digest(source)==m['source']['compressed_sha256']
with source.open('rb') as src,(out/'source.kmb').open('wb') as dst:
    zstandard.ZstdDecompressor().copy_stream(src,dst)
assert digest(out/'source.kmb')==m['source']['raw_sha256']
(out/'input_verified.json').write_text(json.dumps(m,indent=2)+'\n')
print('Verified complete 900Q source',digest(out/'source.kmb'),flush=True)
