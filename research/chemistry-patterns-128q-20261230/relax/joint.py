"""Alternate true angle reassignment with updates of both W and H2_I."""
import variable as var
from fit import *
from adjust import update,decode
from gauge import retag
from dfthcsos.scoreinfra.dfthc_math import evaluate_dfthc_angle_words
from dfthcsos import verify
import json,hashlib

var.target=3.914898005
def run():
    x,d=x0,np.zeros(len(D))
    data=dict(np.load('parent/submission.npz'))
    root=verify.load_inputs('parent/submission.npz')
    words=data['angle_words']
    edges=data['tree_edges']
    records=[]
    for j in range(6):
        val,hist=update(words[:76],edges,ho(x))
        words[:76]=retag(val,np.zeros_like(val),edges)
        V[:]=decode(words[:76],edges)
        order0[:]=assign(ho(x))[2]
        print('assignment step',j,min(t['err'] for t in hist),flush=True)
        trial,d0=var.improve(x,d,155,1.e-6,ridge=.0035,astep=6,dstep=2.,penalty=7.e6,goal=.02013)
        val,hist=update(words[:76],edges,ho(trial))
        words[:76]=retag(val,np.zeros_like(val),edges)
        w=trial[:,:127]
        data.update(W=w,H2_I=trial.sum(1))
        met=evaluate_dfthc_angle_words(words,w,data['H2_I']-w.sum(1),root.S,root.beta_1,root.ref,
                brot=7,tree_edges=edges,energy_upper=root.energy_upper)
        path=f'joint{j}.npz'
        np.savez_compressed(path,**data)
        info=dict(output=path,sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),metrics=met,
                  physical=verify.passes_accuracy(met))
        print(info,flush=True)
        records.append(info)
        Path('joint.json').write_text(json.dumps(records,indent=2)+'\n')
        x,d=trial,d0

if __name__=='__main__':
    run()
