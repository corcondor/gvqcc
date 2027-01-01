"""Verify trial upper bounds using W in the original, nonorthogonal basis."""
import hashlib, json
from pathlib import Path
from rank import *
def measure():
    V=z['Q']
    output={}
    for c in [42,43,44,45,127]:
        src=('refined' if c==44 else 'best')+str(c)+'.npz'
        B=np.load(src)['A']
        weights=np.linalg.solve(R,B)
        phys=(V@(R@weights)).transpose(1,0,2).reshape(len(F),-1)
        error=float(np.linalg.norm(phys@phys.T-F))
        assert abs(error-f(gram(B)))<1.e-9
        output[str(c)]=dict(error_2=error,columns=c,weight_shape=weights.shape,
            weight_le_f64_sha256=hashlib.sha256(weights.astype('<f8').tobytes()).hexdigest())
        np.save('test_W%d.npy'%c,weights)
    return dict(input_sha256=hashlib.sha256(Path('parent/submission.npz').read_bytes()).hexdigest(),
                e2_only=True,trials=output)
if __name__=='__main__':
    print(json.dumps(measure(),indent=2))
