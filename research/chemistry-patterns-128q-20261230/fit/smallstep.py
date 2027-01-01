"""Probe short unrestricted steps across a near-degenerate pair."""
from search import *


if __name__=='__main__':
    x,d=loaded('bp0')
    eig=np.linalg.eigvalsh(ho(x))
    out=dict(eigenvalues=eig[59:63].tolist(),samples=[])
    Q=np.eye(len(D))
    for step in (.000001,.00001,.0001):
        start=x.copy()
        y,v=mo(start,d,guarded(Q,160.,1e-5),4.47e5,72,3.e-7,.003,6,step,mu=31.,goal=.019975)
        entry=dict(step=step,displacement=float(norm(v-d)),**check(y,v))
        out['samples'].append(entry)
        print('short',entry,flush=True)
        Path('smallstep.json').write_text(json.dumps(out,indent=2)+'\n')
