"""Apply an exact two-array XOR patch to the verified 3142 parent."""
from pathlib import Path
import json,hashlib,lzma,sys
import numpy as np
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def apply(src,out,here):
 patch=here/'coeff.patch.xz'
 r=json.loads((here/'coefficient.json').read_text())
 assert digest(src)==r['parent_npz_sha256'] and digest(patch)==r['patch_sha256']
 assert r['changed_keys']==['W','H2_I']
 assert not out.exists()
 par=dict(np.load(src,allow_pickle=False))
 update=np.frombuffer(lzma.decompress(patch.read_bytes()),'u1').reshape(8,-1).T.copy().view('<u8').ravel()
 for k in r['changed_keys']:
  x=par[k];assert x.dtype==np.float64
  par[k]=(x.ravel().view('<u8')^update[:x.size]).view('<f8').reshape(x.shape)
  update=update[x.size:]
 assert len(update)==0
 np.savez_compressed(out,**par)
 assert digest(out)==r['npz_sha256'],"check NumPy and zlib versions for deterministic zip format"
 print(digest(out))
if __name__=='__main__':apply(Path(sys.argv[1]),Path(sys.argv[2]),Path(__file__).resolve().parent)
