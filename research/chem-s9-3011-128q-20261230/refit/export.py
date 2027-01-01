from pathlib import Path
import numpy as np,sys,shutil
from dfthcsos import verify
def write(parent,solution,target):
 parent=Path(parent)
 doc=dict(np.load(parent/'submission.npz',allow_pickle=False))
 delta=dict(np.load(solution,allow_pickle=False))
 assert set(delta)=={'W','H2_I'}
 doc.update(delta)
 inputs=verify.load_inputs(doc)
 mt=verify.evaluate_words(inputs,doc['angle_words'],doc['tree_edges'],7)
 model=verify.heuristic_costs(76,*doc['W'].shape,7)
 score=mt['lambda_eff']*(model['toffoli']+2*3011)*405
 print(solution,mt,score,flush=True)
 if not verify.passes_accuracy(mt) or score>=241066776.9655535:raise ValueError('not improved')
 d=Path(target); d.mkdir(exist_ok=False)
 for k in range(15):shutil.copyfile(parent/f'angle_k_{k}.kmb',d/f'angle_k_{k}.kmb')
 np.savez(d/'submission.npz',**doc)
if __name__=='__main__':write(*sys.argv[1:])
