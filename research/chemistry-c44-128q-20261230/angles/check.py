"""Check the first update of the discrete sweep, plus a single-angle cost."""
from sweep import *
from tempfile import TemporaryDirectory
import os

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    orig,edges,W,F=inputs(Path(sys.argv[1]),Path(sys.argv[2]))
    words=orig[76:]
    cand=approx(W,words,edges,F)[:1300]
    d,L=interaction(words,edges,W,F,cand)
    i=int(np.argmin(d))
    assert cand[i,1:].tolist()==[282,65,1]
    D,X=matrix(words,edges,W)
    j,b=divmod(int(cand[i,1]),127)
    changed=select(words,cand,[i])
    D2,_=matrix(changed,edges,W)
    C=D2[j]@D[j].T@np.linalg.inv(D[j]@D[j].T)
    T=W.copy()
    T[j]=np.linalg.solve(C.T,W[j])
    new=T.transpose(0,2,1)@D2
    np.testing.assert_allclose(d[i],e2(new,F)**2-e2(X,F)**2,atol=1.e-14,rtol=0.)
    expected=json.loads(Path(__file__).with_name('sweep.json').read_text())
    cwd=Path.cwd()
    try:
        with TemporaryDirectory() as tmp:
            os.chdir(tmp)
            r=run(W,words,edges,F,1)
            np.testing.assert_allclose(r[0][-1],expected['rounds'][0]['refitted_e2'],atol=1.e-12,rtol=0.)
    finally:
        os.chdir(cwd)
    print('single-angle cost and first round verified')
