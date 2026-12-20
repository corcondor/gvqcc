"""Create a fixed-angle coefficient update, validate it and serialize its exact bitwise difference."""
import argparse, hashlib, lzma, json
from pathlib import Path
import numpy as np
from dfthcsos.verify import evaluate_words,load_inputs
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
parser=argparse.ArgumentParser()
parser.add_argument('src',type=Path)
parser.add_argument('solution',type=Path)
parser.add_argument('out',type=Path)
a=parser.parse_args()
assert digest(a.src)=='b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0'
par=dict(np.load(a.src,allow_pickle=False))
saved=par.copy()
z=np.load(a.solution,allow_pickle=False)
u=par["W"].size
par["W"]=z[:u].reshape(par["W"].shape)
par["H2_I"]=z[u:].reshape(par["H2_I"].shape)+par["W"].sum(axis=1)
assert np.isfinite(z).all()
for key in par:
 if key not in ('W','H2_I'):assert par[key].tobytes()==saved[key].tobytes()
assert np.array_equal(par["angle_words"],saved["angle_words"])
res=evaluate_words(load_inputs(par),par["angle_words"],par["tree_edges"],7)
assert res["error_1"]<.02 and res["error_2"]<.02 and res["E_gap"]>3.914898 and res["Lambda"]>49 and res["lambda_eff"]<46.86152787070732
report={k:float(res[k])for k in ('error_1','error_2','E_gap','Lambda','lambda_eff')}
report['score_at_3142']=report['lambda_eff']*405*12706
a.out.mkdir()
path=a.out/'submission.npz'
np.savez_compressed(path,**par)
report['npz_sha256']=digest(path)
report['parent_npz_sha256']=digest(a.src)
for k in ('W','H2_I'):
 report['max_abs_change_'+k]=np.max(np.abs(saved[k]-par[k])).item()
 report['norm_change_'+k]=np.linalg.norm(saved[k]-par[k]).item()
report['changed_keys']=['W','H2_I']
delta=np.concatenate([np.bitwise_xor(saved[k].ravel().view('<u8'),par[k].ravel().view('<u8')) for k in report['changed_keys']])
patch=a.out/'coeff.patch.xz'
patch.write_bytes(lzma.compress(delta.view('u1').reshape(-1,8).T.tobytes()))
report['patch_sha256']=digest(patch)
s=json.dumps(report,indent=2)
(a.out/'coefficient.json').write_text(s+'\n')
print(s)
