from pathlib import Path
import os,sys
p=Path("research/q36_hmr_exact_guard").resolve()
sys.path.insert(0,str(p))
import reproduce as r
cross=r.cross
official=cross.reconstruct(cross.lzma.decompress(cross.base64.b64decode(cross.DONOR_B64,validate=True)))
assert r.sha(official)=="c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87"
orig=cross.fuse(official);base=cross.pr469.prune(orig);raw,_=cross.merge(orig,base,"469")
assert r.sha(raw)=="6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4"
new,report=r.emit(raw)
assert r.sha(new)=="4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e"
out=Path(os.environ["RUNNER_TEMP"])/"q36-donors";out.mkdir(exist_ok=True)
(out/"integrated478.kmb").write_bytes(raw);(out/"hmr488.kmb").write_bytes(new)
print("EXACT_478_488_DONORS_READY")
