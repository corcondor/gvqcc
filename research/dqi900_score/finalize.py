from pathlib import Path
import hashlib,json,os,sys,zstandard as z
out=Path(sys.argv[1]);raw=out/'candidate.kmb';compressed=out/('candidate-'+os.environ['GITHUB_RUN_ID']+'.kmb.zst')
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
with raw.open('rb') as src,compressed.open('wb') as dst:z.ZstdCompressor(level=8).copy_stream(src,dst)
r=json.loads((out/'candidate_static.json').read_text());r.update(raw_sha256=sha(raw),compressed_sha256=sha(compressed),compressed_file=compressed.name,source_commit=os.environ['GITHUB_SHA'],official_score_updated=False,adopted=False)
(out/'candidate_manifest.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r),flush=True)
